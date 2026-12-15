"""Check B, order 100: comparisons of the ball replay with the decimal file and with the factor archive,
exact checks over Q of the stage data, and low-order residuals of the decimal file."""
import json
import zipfile
from collections import defaultdict

from flint import arb, fmpq as Q


def exact_checks(sy, log):
    """Over Q: the predecessor identities of every stage whose moment row and weights are exact and refer
    only to rows with exact moments.  Returns counts per kind."""
    counts = defaultdict(lambda: [0, 0])          # kind -> [g identities checked, m identities checked]
    for i in range(1, len(sy.x)):
        fq, k, x = sy.fq[i], sy.k[i], sy.x[i]
        if fq is None or k == 0:
            continue
        kind = sy.kind[i]
        tg = [fq[h + 1] / (h + 1) for h in range(k)]
        tm = [fq[h + 1] - x * fq[h] for h in range(k)]
        for which, comb, target in (('g', sy.gq[i], tg), ('m', sy.mq[i], tm)):
            if comb is None or any(sy.fq[j] is None for j, w in comb):
                continue
            rep = [Q(0)] * k
            for j, w in comb:
                fj = sy.fq[j]
                for h in range(k):
                    rep[h] += w * fj[h]
            assert rep == target, (sy.name, i, kind, which)
            counts[kind][0 if which == 'g' else 1] += 1
    log('exact identities over Q (' + sy.name + '), kind: [g, m] checked:', dict(counts))
    return dict(counts)


def ball_max(vals):
    best = None
    for v in vals:
        u = v.mid() + v.rad() if v >= 0 else -(v.mid()) + v.rad()
        u = abs(v.mid()) + v.rad()
        if best is None or u > best:
            best = u
    return best


def compare_decimals(A, b, nodes, path, log):
    n = len(b)
    tol = arb('1e-180')
    worst, worst_at = arb(0), None
    worst_b = arb(0)
    maxa, maxb, maxrad = arb(0), arb(0), arb(0)
    dec = {}
    bdec = {}
    seen = 0
    with open(path) as fh:
        for line in fh:
            if line.startswith('#') or not line.strip():
                continue
            t = line.split()
            if t[0] == 'a':
                i, j = int(t[1]) - 1, int(t[2]) - 1
                assert j < i
                d = arb(t[3])
                dec[i, j] = d
                ex = A[i][j]
            else:
                j = int(t[1]) - 1
                d = arb(t[2])
                bdec[j] = d
                ex = b[j]
                e = abs(ex - d)
                if (e.mid() + e.rad()) > worst_b:
                    worst_b = e.mid() + e.rad()
            seen += 1
            e = abs(ex - d)
            sc = e / max(arb(1), abs(d))
            u = sc.mid() + sc.rad()
            if u > worst:
                worst, worst_at = u, line.split()[:3]
            ad = abs(ex.mid()) + ex.rad()
            if t[0] == 'a' and ad > maxa:
                maxa = ad
            if t[0] == 'b' and ad > maxb:
                maxb = ad
            if ex.rad() > maxrad * max(arb(1), abs(ex.mid())):
                maxrad = ex.rad() / max(arb(1), abs(ex.mid()))
    missing = [(i, j) for i in range(n) for j in range(i) if (i, j) not in dec]
    zero_ok = all((abs(A[i][j]) < tol) for i, j in missing)
    log('decimal file: entries read', seen, '; strictly lower entries not listed', len(missing),
        '(all |a| < 1e-180:', zero_ok, ')')
    log('decimal file: max over entries of |exact - printed| / max(1,|printed|) <=', worst.str(5), 'at', worst_at,
        '; claim 1e-180 holds:', bool(worst < tol))
    log('decimal file: max |b_exact - b_printed| <=', worst_b.str(5), '; claim 1e-249 holds:', bool(worst_b < arb('1e-249')))
    log('rebuilt tableau: max |a| =', maxa.str(8), '; max |b| =', maxb.str(8), '; max relative radius', maxrad.str(3))
    # row sums of the printed decimals against the designed nodes
    worst_rs = arb(0)
    for i in range(n):
        s = arb(0)
        for j in range(i):
            if (i, j) in dec:
                s += dec[i, j]
        e = abs(s - arb(nodes[i]))
        u = e.mid() + e.rad()
        if u > worst_rs:
            worst_rs = u
    log('decimal file: max |row sum - designed node| <=', worst_rs.str(5), '; claim 1e-850 holds:', bool(worst_rs < arb('1e-850')))
    # low-order conditions evaluated on the printed decimals (treated as exact numbers)
    Ad = [[dec.get((i, j), arb(0)) for j in range(i)] for i in range(n)]
    bd = [bdec[j] for j in range(n)]
    for label, cvec in (('c = row sums of the decimals', [sum(r, arb(0)) for r in Ad]),
                        ('c = designed nodes', [arb(x) for x in nodes])):
        Ac = [sum((Ad[i][j] * cvec[j] for j in range(i)), arb(0)) for i in range(n)]
        Ac2 = [sum((Ad[i][j] * cvec[j] ** 2 for j in range(i)), arb(0)) for i in range(n)]
        AAc = [sum((Ad[i][j] * Ac[j] for j in range(i)), arb(0)) for i in range(n)]
        dot = lambda u, v: sum((p * q for p, q in zip(u, v)), arb(0))
        res = {'b.1 - 1': dot(bd, [arb(1)] * n) - 1, '2 b.c - 1': 2 * dot(bd, cvec) - 1,
               '3 b.c^2 - 1': 3 * dot(bd, [c * c for c in cvec]) - 1, '6 b.Ac - 1': 6 * dot(bd, Ac) - 1,
               '4 b.c^3 - 1': 4 * dot(bd, [c ** 3 for c in cvec]) - 1, '8 b.(c o Ac) - 1': 8 * dot(bd, [c * a for c, a in zip(cvec, Ac)]) - 1,
               '12 b.Ac^2 - 1': 12 * dot(bd, Ac2) - 1, '24 b.AAc - 1': 24 * dot(bd, AAc) - 1}
        log('decimal file, residuals with', label + ':', {k: v.str(5) for k, v in res.items()})
    # the same with the rebuilt tableau
    cv = [arb(x) for x in nodes]
    Ac = [sum((A[i][j] * cv[j] for j in range(i)), arb(0)) for i in range(n)]
    AAc = [sum((A[i][j] * Ac[j] for j in range(i)), arb(0)) for i in range(n)]
    r6 = 6 * sum((p * q for p, q in zip(b, Ac)), arb(0)) - 1
    r24 = 24 * sum((p * q for p, q in zip(b, AAc)), arb(0)) - 1
    log('rebuilt tableau (balls): 6 b.Ac - 1 =', r6.str(5), '; 24 b.AAc - 1 =', r24.str(5))
    # size of the terms that cancel in b.Ac
    terms = ball_max([b[i] * Ac[i] for i in range(n)])
    log('rebuilt tableau: max_i |b_i (Ac)_i| =', terms.str(5))


def compare_factors(systems, zpath, log):
    z = zipfile.ZipFile(zpath)
    for side, sy, kdeg in (('forward', systems[0], 48), ('adjoint', systems[1], 49)):
        recs = [json.loads(line) for line in z.read(side + '.moves').decode().splitlines()]
        stages, last = recs[:-1], recs[-1]
        assert len(stages) == len(sy.x), (side, len(stages), len(sy.x))
        worst = arb(0)
        bad = 0
        nval = 0
        for i, (x, f0, g, m) in enumerate(stages):
            assert Q(x) == sy.x[i], (side, i)
            pairs = [(arb(f0), sy.f[i][0])]
            for theirs, mine in ((g, sy.g[i]), (m, sy.m[i])):
                dt, dm = defaultdict(lambda: arb(0)), defaultdict(lambda: arb(0))
                for j, w in theirs:
                    dt[j] += arb(w)
                for j, w in mine:
                    dm[j] += w
                for j in set(dt) | set(dm):
                    pairs.append((dt[j], dm[j]))
            for a, bb in pairs:
                nval += 1
                if not a.overlaps(bb):
                    bad += 1
                d = abs(a - bb) / max(arb(1), abs(a))
                u = d.mid() + d.rad()
                if u > worst:
                    worst = u
        ids, inv = last
        mine_ids, _, _, mine_inv = sy.basis(kdeg, 0)
        same_ids = ids == mine_ids
        wi = arb(0)
        for r1, r2 in zip(inv, mine_inv):
            for a, bb in zip(r1, r2):
                a = arb(a)
                if not a.overlaps(bb):
                    bad += 1
                d = abs(a - bb) / max(arb(1), abs(a))
                u = d.mid() + d.rad()
                if u > wi:
                    wi = u
        log(f'factor archive {side}: {len(stages)} stages, {nval} values (f0, g and m weights); not overlapping: {bad};'
            f' max relative difference {worst.str(3)}; coefficient rows: same ids {same_ids}, max relative difference {wi.str(3)}')
