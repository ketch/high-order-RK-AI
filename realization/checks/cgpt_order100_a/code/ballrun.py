"""Check A of cgpt/order100: ball-arithmetic replay of the construction with the recorded choices, and
comparisons with ChatGPT's numerical files.

Usage: python3 ballrun.py PREC CHOICES ZIP DECIMALS OUTPREFIX [--taylor MAXDEG PREC2]

1. Replays o100.py in arb at PREC bits with the pivot choices recorded modulo 1000003 (OUT.choices).
   Every ball encloses the exact rational quantity.
2. Compares the stage data of the factored archive (forward.moves, adjoint.moves: node, f(1), sparse
   integration and multiplication weights, dense-output selection and inverse) with these enclosures.
3. Builds the ordinary 769-stage tableau (Theorem E) in balls; compares every printed decimal of DECIMALS;
   encloses max |a|, max |b|, the bush values (k+1) b.c^k - 1 for k <= 101 (c = the exact nodes).
4. Builds the ordinary tableau a second time, from the archive alone (own reader, own realization and join),
   compares it with 3, and writes its midpoints (OUTPREFIX_zip_tableau.pkl) for the Taylor tests.
"""
import io
import json
import pickle
import sys
import time
import zipfile

from flint import arb, arb_mat, fmpq, ctx

import o100
from o100 import log
from rings import Ball


def parse_ball(s):
    return arb(s)


class MovesSystem:
    """The realization (Lemma A, unit-diagonal rows) of the stage data stored in a .moves file."""

    def __init__(self, lines, linear, mid=False):
        R = self.R = Ball()
        arb_in = (lambda t: arb(t).mid()) if mid else arb
        self.linear = linear
        self.x, self.A, self.Rw, self.z, self.moves, self.f0 = [], [], [], [], [], []
        recs = [json.loads(l) for l in lines if l.strip()]
        self.ids, inv = recs[-1]
        self.inv = [[arb_in(t) for t in r] for r in inv]
        for rec in recs[:-1]:
            x, f0, g, m = rec
            x = fmpq(x)
            i = len(self.x)
            g = [(j, arb_in(w)) for j, w in g]
            m = [(j, arb_in(w)) for j, w in m]
            mm = [arb(0)] * i
            for j, w in m:
                for l, t in enumerate(self.Rw[j]):
                    if not t.is_zero():
                        mm[l] += w * t
            for l in range(i):
                if self.x[l] == x:
                    assert mm[l].contains(0)
                    mm[l] = arb(0)
                elif not mm[l].is_zero():
                    mm[l] = mm[l] / arb(x - self.x[l])
            a = [arb(0)] * i
            for j, w in g:
                for l, t in enumerate(self.Rw[j]):
                    if not t.is_zero():
                        a[l] += w * t
            for l in range(i):
                if not mm[l].is_zero():
                    for q, t in enumerate(self.A[l]):
                        a[q] += mm[l] * t
            zz = arb_in(f0) + sum((mm[l] * self.z[l] for l in range(i) if not mm[l].is_zero()), arb(0))
            self.x.append(x); self.A.append(a); self.z.append(zz)
            self.Rw.append([-t for t in mm] + [arb(1)])
            self.moves.append((g, m)); self.f0.append(arb_in(f0))
        # support of the terminal row as stored (exact zeros only where the stored weights give exact zeros)
        self.mask = [sum(1 << l for l, t in enumerate(r) if not t.is_zero()) for r in self.Rw]

    def coefficients(self, k):
        n = len(self.x)
        assert len(self.ids) == k + 1
        rows = [self.Rw[j] + [arb(0)] * (n - len(self.Rw[j])) for j in self.ids]
        return (arb_mat(self.inv) * arb_mat(rows)).tolist()


def compare_moves(S, M, name):
    """Compare my enclosures (System S) with the archive's stage data (MovesSystem M)."""
    assert len(S.x) == len(M.x), (name, len(S.x), len(M.x))
    worst, bad, n = arb(0), 0, 0
    def upd(mine, theirs, where):
        nonlocal worst, bad, n
        n += 1
        d = mine - theirs
        if not d.contains(0):
            bad += 1
            if bad <= 5:
                print("  disjoint", name, where, mine.str(10), theirs.str(10))
        rel = abs(d) / max(arb(1), abs(theirs))
        if rel.upper() > worst.upper():
            worst = rel.upper()
    for i in range(len(S.x)):
        assert S.x[i] == M.x[i], (name, i)
        upd(S.fs[i][0], M.f0[i], (i, "f0"))
        for which in (0, 1):
            mine, theirs = {}, {}
            for j, w in S.moves[i][which]:
                mine[j] = mine.get(j, arb(0)) + w
            for j, w in M.moves[i][which]:
                theirs[j] = theirs.get(j, arb(0)) + w
            for j in set(mine) | set(theirs):
                upd(mine.get(j, arb(0)), theirs.get(j, arb(0)), (i, "gm"[which], j))
    return n, bad, worst


def compare_decimals(A, b, path):
    tol = arb("1e-180")
    worst, wrad, n, bad, seen = arb(0), arb(0), 0, 0, set()
    for line in open(path):
        p = line.split()
        if not p or p[0].startswith("#"):
            continue
        if p[0] == "a":
            key, x, v = ("a", int(p[1]), int(p[2])), A[int(p[1]) - 1][int(p[2]) - 1], p[3]
        else:
            key, x, v = ("b", int(p[1])), b[int(p[1]) - 1], p[2]
        assert key not in seen
        seen.add(key)
        dv = arb(v)
        err = abs(x - dv) / max(arb(1), abs(dv))
        if not (err < tol):
            bad += 1
            if bad <= 3:
                print("  decimal mismatch at %s: %s" % (key, err.str(5)))
        elif err.upper() > worst.upper():
            worst = err.upper()
        r = arb(x.rad())
        if r > wrad:
            wrad = r
        n += 1
    s = len(b)
    assert n == s * (s - 1) // 2 + s == len(seen)
    return n, bad, worst, wrad


def summarize(A, b, nodes, tag):
    s = len(b)
    rs = max((abs(sum(A[i], arb(0)) - arb(nodes[i])) for i in range(s)), key=lambda t: t.upper())
    c = [arb(x) for x in nodes]
    bush, pw = [], [arb(1)] * s
    for k in range(102):
        bush.append((k + 1) * sum((bi * w for bi, w in zip(b, pw)), arb(0)) - 1)
        pw = [w * ci for w, ci in zip(pw, c)]
    ok = all(t.contains(0) for t in bush[:100])
    maxA = max((abs(t).upper() for r in A for t in r), key=lambda u: u.mid())
    maxb = max((abs(t).upper() for t in b), key=lambda u: u.mid())
    log("[%s] max |row sum - node| <= %s; bush k <= 99 enclose 0: %s; 101 b.c^100 - 1 = %s; 102 b.c^101 - 1 = %s"
        % (tag, rs.upper().str(5), ok, bush[100].str(25), bush[101].str(10)))
    log("[%s] max |a| <= %s, max |b| <= %s" % (tag, maxA.str(10), maxb.str(10)))
    return bush


def main():
    prec = int(sys.argv[1])
    choices, zpath, dec, out = sys.argv[2:6]
    ctx.prec = prec
    R = Ball()
    ch = o100.Chooser(R, pickle.load(open(choices, "rb")))
    base, warm = o100.seeds()
    masks, _ = o100.opening_masks(warm)
    S, T, A, b, nodes, h3, zeros, pool = o100.build_all(R, ch, base, warm, masks)
    ch.done()
    log("ball replay done at %d bits; H3 stages" % prec, h3, "; ring statistics", R.stats)
    rho = T.Rw[-1]
    log("terminal row: %d entries, exact zeros at one-based stages %s; others certified nonzero: %s"
        % (len(rho), [l + 1 for l, t in enumerate(rho) if t.is_zero()],
           all(not t.contains(0) for t in rho if not t.is_zero())))
    log("forward z: all certified nonzero: %s; min |z| >= %s" % (all(not t.contains(0) for t in S.z),
                                                                   min((abs(t).lower() for t in S.z), key=lambda u: u.mid()).str(5)))
    summarize(A, b, nodes, "rebuild")
    n, bad, worst, wrad = compare_decimals(A, b, dec)
    log("decimals: %d compared, %d with |exact - v| / max(1,|v|) not certified < 1e-180; largest bound among the "
        "others %s; largest enclosure radius %s" % (n, bad, worst.str(5), wrad.str(5)))
    # the factored archive
    with zipfile.ZipFile(zpath) as zf:
        fw = zf.read("forward.moves").decode().splitlines()
        ad = zf.read("adjoint.moves").decode().splitlines()
    MF, MA = MovesSystem(fw, False), MovesSystem(ad, True)
    for name, Sx, Mx, k in (("forward", S, MF, 48), ("adjoint", T, MA, 49)):
        n, bad, worst = compare_moves(Sx, Mx, name)
        ids = Sx.basis(k, 0)[0]
        inv = Sx.basis(k, 0)[3]
        ok_ids = list(ids) == list(Mx.ids)
        bi, wi = 0, arb(0)
        for r1, r2 in zip(inv, Mx.inv):
            for u, v in zip(r1, r2):
                d = u - v
                if not d.contains(0):
                    bi += 1
                if (abs(d) / max(arb(1), abs(v))).upper() > wi.upper():
                    wi = (abs(d) / max(arb(1), abs(v))).upper()
        log("archive %s: %d stage numbers compared, %d disjoint from my enclosures, largest relative difference "
            "bound (over all) %s; dense-output selection equal: %s; inverse: %d disjoint, largest bound %s"
            % (name, n, bad, worst.str(5), ok_ids, bi, wi.str(5)))
    A2, b2, nodes2, h32 = o100.join(MF, [0] + list(range(370, 380)), pool, MA)
    assert nodes2 == nodes
    summarize(A2, b2, nodes, "archive")
    worst, bad = arb(0), 0
    for r1, r2 in zip(A + [b], A2 + [b2]):
        for u, v in zip(r1, r2):
            if not (u - v).contains(0):
                bad += 1
            e = (abs(u - v) / max(arb(1), abs(u))).upper()
            if e > worst:
                worst = e
    log("ordinary tableau from the archive vs rebuild: %d entries disjoint; largest relative difference bound %s"
        % (bad, worst.str(5)))
    mid = lambda t: t.mid().man_exp()
    pickle.dump(dict(A=[[tuple(map(int, mid(t))) for t in r] for r in A2], b=[tuple(map(int, mid(t))) for t in b2],
                     nodes=[str(x) for x in nodes], prec=prec), open(out + "_zip_tableau.pkl", "wb"))
    pickle.dump(dict(A=[[tuple(map(int, mid(t))) for t in r] for r in A], b=[tuple(map(int, mid(t))) for t in b],
                     nodes=[str(x) for x in nodes], prec=prec), open(out + "_rebuild_tableau.pkl", "wb"))
    log("done")


if __name__ == "__main__":
    main()
