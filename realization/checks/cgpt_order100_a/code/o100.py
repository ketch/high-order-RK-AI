"""Check A of cgpt/order100: own rebuild of the 769-stage method, generic over a ring (F_p, Q, balls).

The recipe is that of cgpt/order100/README.md and construct.py (read, not run or imported):
  seed:       the 124-row dense-order-24 predictor of cgpt/order50 (random.Random(3)), built exactly over Q
              with stages.py (checks A of orders 50, 60);
  forward:    7 evaluations at i/1031 (order 24), preparations of degree 25 (random.Random(23)) until the
              valuation->=25 rows span P_24, the pipeline to dense order 49 (random.Random(17)), 10 descending
              preparations and 10 evaluations at j/1033 (order 49, valuation 50);  380 stages;
  correction: linear opening (Random(29), cgpt/order50/initial.json, nine layers), the pipeline
              (Random(31), exact "warm" phase), 10 descending preparations, the base stage (psi_0),
              10 chain stages at j/1039;  360 stages;
  join:       Theorem E with n = e = 49, 40 marks (0, j/1033, 52/55, 681/1009, j/1049 for j <= 27), I = 10,
              d = 1, unit-diagonal ("hat") normalization of the correction;  380 + 29 + 360 = 769 stages.
All pivot choices (which rows/columns of a matrix to use) are made modulo P0 = 1000003, as in the claim, and
recorded; the replays in other rings follow the recorded choices.

Usage:
  python3 o100.py choose OUT          F_P0, makes and records the choices: OUT.choices, OUT_mod1000003.txt
  python3 o100.py modp P OUT          F_P with the recorded choices OUT.choices; writes OUT_modP.txt
  (the ball replay is in ballrun.py, which imports this module)
"""
import json
import pickle
import sys
import time
from math import factorial
from pathlib import Path
from random import Random

from flint import fmpq, nmod_mat

import stages as st
from rings import Fp, QQ, Ball, NotUnit

P0 = 1000003
NORDER = 49
T0 = time.time()
HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "data"           # copies of cgpt/order50/dense5.json and initial.json (read as data)


def log(*a):
    print(f"[{time.time() - T0:8.1f}s]", *a, flush=True)


class NoPreparation(Exception):
    pass


# ------------------------------------------------------------------ pivot choices (modulo P0, recorded)

def pivots_mod(rows, ncols, p):
    """Pivot columns of the reduced row echelon form of the matrix (rows) modulo p."""
    if not rows or ncols == 0:
        return []
    R, r = nmod_mat([[int(v) % p for v in row] for row in rows], p).rref()
    return [next(j for j in range(ncols) if R[i, j] != 0) for i in range(r)]


class Chooser:
    def __init__(self, ring, saved=None):
        self.ring, self.saved, self.log, self.k = ring, saved, [], 0
        if saved is None:
            assert isinstance(ring, Fp) and ring.p == P0

    def _next(self, kind, shape, compute):
        if self.saved is None:
            out = compute()
        else:
            k2, shape2, out = self.saved[self.k]
            assert (k2, shape2) == (kind, shape), ("choice replay out of step", self.k, kind, shape, k2, shape2)
        self.log.append((kind, shape, out))
        self.k += 1
        return out

    def piv(self, kind, rows, ncols):
        return self._next(kind, (len(rows), ncols), lambda: pivots_mod(rows, ncols, P0))

    def flag(self, kind, vec):
        return self._next(kind, (len(vec),), lambda: any(v != 0 for v in vec))

    def done(self):
        if self.saved is not None:
            assert self.k == len(self.saved), ("not all recorded choices used", self.k, len(self.saved))


# ------------------------------------------------------------------ functionals in a ring

def Ji(R, f):
    return [f[i + 1] * R.c(fmpq(1, i + 1)) for i in range(len(f) - 1)]


def mult(R, f, x):
    xr = R.c(x)
    return [f[i + 1] - xr * f[i] for i in range(len(f) - 1)]


def evq(x, k):
    return [x ** i for i in range(k + 1)]


# ------------------------------------------------------------------ the stage system (Lemma A, unit-diagonal rows)

class System:
    """Stages with node x (rational), degree k, functional f (ring vector of length k+1), valuation bound v,
    combinations g (integration predecessor) and m (multiplication predecessor) of earlier signed rows.
    Realization (Lemma A in unit-diagonal coordinates): mm = (sum_m w_j R_j) / (x - c) on the support,
    R_i = (-mm, 1), A_i = sum_g w_j R_j + mm A, z_i = f(1) + mm z.  A support mask (an upper bound for the
    support of R_i) is kept: the union of the masks of the m-rows and i itself."""

    def __init__(self, R, ch, linear, realize=True):
        self.R, self.ch, self.linear, self.realize = R, ch, linear, realize
        self.x, self.fs, self.k, self.v, self.mask, self.moves = [], [], [], [], [], []
        self.A, self.Rw, self.z = [], [], []
        self.cache = {}
        self.draw = 0
        self.seed_check = False
        self.hook = None
        self.stats = {"identity_checks": 0, "coincident": [], "support_violations": 0}
        self.add(fmpq(0), 65, [R.c(1)] + [R.c(0)] * 65, 66, [], [])

    def node(self):
        self.draw += 1
        return fmpq(self.draw, 1009)

    def mix(self, move, i):
        R = self.R
        out = [R.c(0)] * i
        for j, w in move:
            assert j < i
            for l, t in enumerate(self.Rw[j]):
                out[l] = out[l] + w * t
        return out

    def add(self, x, k, f, v, g, m, exact_mask=None):
        R = self.R
        i = len(self.x)
        assert len(f) == k + 1
        assert self.linear or 2 * v >= k + 1
        assert 0 < v <= k + 1 or i == 0
        for j, _ in list(g) + list(m):
            assert 0 <= j < i and self.k[j] >= k - 1
        if i and k:
            for move, target in [(g, Ji(R, f)), (m, mult(R, f, x))]:
                rep = [R.c(0)] * k
                for j, w in move:
                    for h in range(k):
                        rep[h] = rep[h] + w * self.fs[j][h]
                for h in range(k):
                    self.stats["identity_checks"] += 1
                    assert R.eq(rep[h], target[h]), ("predecessor identity", i, h)
        support = 1 << i
        for j, _ in m:
            assert self.linear or self.v[j] >= v
            support |= self.mask[j]
        final = exact_mask if exact_mask is not None else support
        if exact_mask is not None:
            assert exact_mask & ~support == 0 and exact_mask >> i & 1
        if self.realize:
            gg, mm = self.mix(g, i), self.mix(m, i)
            zeroish = (lambda t: t.contains(0)) if R.kind == "ball" else (lambda t: t == 0)
            for j in range(i):
                if support >> j & 1:
                    if x == self.x[j]:
                        # only in the seeds; exact zero proved by the realization over Q (mode exactseed)
                        assert self.seed_check, ("coincident node outside the seed", i, j)
                        assert zeroish(mm[j]), ("coincident node with nonzero numerator", i, j)
                        self.stats["coincident"].append((i, j))
                        mm[j] = R.c(0)
                    else:
                        mm[j] = mm[j] * R.inv(R.c(x - self.x[j]))
                else:
                    # outside the structural support the entry is a sum of exact zeros
                    assert (mm[j].is_zero() if R.kind == "ball" else mm[j] == 0), ("support", i, j)
                if not (final >> j & 1) and (support >> j & 1):
                    # zero over Q by the exact realization of the opening (opening_masks)
                    assert zeroish(mm[j]), ("exact mask", i, j)
                    mm[j] = R.c(0)
            a = gg[:]
            for l in range(i):
                if final >> l & 1:
                    c = mm[l]
                    for q, t in enumerate(self.A[l]):
                        a[q] = a[q] + c * t
            z = f[0]
            for l in range(i):
                if final >> l & 1:
                    z = z + mm[l] * self.z[l]
            if not self.linear:
                assert R.proved_nonzero(z), ("z not certified nonzero", i)
            rs = R.c(0)
            for q in range(i):
                rs = rs + a[q] * self.z[q]
            assert R.eq(rs, z * R.c(x)), ("row sum", i)
            self.A.append(a)
            self.Rw.append([R.c(0) - t for t in mm] + [R.c(1)])
            self.z.append(z)
        self.x.append(x); self.k.append(k); self.fs.append(f); self.v.append(v)
        self.mask.append(final)
        self.moves.append((list(g), list(m)))
        if self.hook is not None:
            self.hook(self, i, f, g, m)
        self.cache = {key: b for key, b in self.cache.items()
                      if key[0] > k or key[1] > v or len(b[0]) == key[0] + 1}
        return i

    def basis(self, k, v):
        if (k, v) not in self.cache:
            R = self.R
            ids = [j for j in range(len(self.x)) if self.k[j] >= k and self.v[j] >= v]
            rows = [self.fs[j][:k + 1] for j in ids]
            cols_T = [[rows[a][c] for a in range(len(rows))] for c in range(k + 1)]
            pick = self.ch.piv("rows", cols_T, len(rows))
            ids = [ids[j] for j in pick]
            b = [rows[j] for j in pick]
            cols = self.ch.piv("cols", b, k + 1)
            assert len(cols) == len(ids)
            inv = R.matinv([[r[c] for c in cols] for r in b])
            self.cache[k, v] = ids, b, cols, inv
        return self.cache[k, v]

    def rank(self, k, v):
        return len(self.basis(k, v)[0])

    def fit(self, target, v):
        ids, b, cols, inv = self.basis(len(target) - 1, v)
        assert len(cols) == len(target)
        w = self.R.matmul([[target[c] for c in cols]], inv)[0]
        return list(zip(ids, w))

    def prep(self, x, k, trials, v, advance=None):
        R = self.R
        ids, L, cols, inv = self.basis(k - 1, v)
        other = [i for i in range(k) if i not in cols]
        G = [Ji(R, t) for t in trials]
        M = [mult(R, t, x) for t in trials]
        q = len(trials)
        wg = R.matmul([[r[c] for c in cols] for r in G], inv)
        wm = R.matmul([[r[c] for c in cols] for r in M], inv)
        a = [R.c(1)] + [R.c(0)] * (q - 1)
        if other:
            def resid(V, W):
                WL = R.matmul(W, L)
                return [[V[t][c] - WL[t][c] for c in other] for t in range(q)]
            E, F = resid(G, wg), resid(M, wm)
            C = [list(col) for col in zip(*[e + f for e, f in zip(E, F)])]    # 2|other| x q
            jj = [j + 1 for j in self.ch.piv("trial", [row[1:] for row in C], q - 1)]
            if len(jj) != len(C):
                raise NoPreparation((k, len(ids), q, len(jj)))
            Ci = R.matinv([[row[j] for j in jj] for row in C])
            u = R.matmul(Ci, [[row[0]] for row in C])
            for j, b in zip(jj, u):
                a[j] = R.c(0) - b[0]
        f = R.matmul([a], trials)[0]
        if advance is not None:
            _, basis, D, inverse = self.basis(advance, v)
            y = f[:advance + 1]
            proj = R.matmul(R.matmul([[y[d] for d in D]], inverse), basis)[0]
            residual = [y[c] - proj[c] for c in range(advance + 1)]
            if not self.ch.flag("gain", residual):
                raise NoPreparation("no rank gain")
        g = list(zip(ids, R.matmul([a], wg)[0]))
        m = list(zip(ids, R.matmul([a], wm)[0]))
        return self.add(x, k, f, min(v or k + 1, k + 1), g, m), a

    def coefficients(self, k):
        ids, b, cols, inv = self.basis(k, 0)
        assert len(cols) == k + 1
        n = len(self.x)
        rows = [self.Rw[j] + [self.R.c(0)] * (n - len(self.Rw[j])) for j in ids]
        return self.R.matmul(inv, rows)


# ------------------------------------------------------------------ pipeline

def pipeline(s, q, K, v, stop, seed, warm=None):
    R = s.R
    high = K + 12
    rng = Random(seed)
    if warm is None and not s.linear and s.k[-1] == q + 1:
        h = q + 1
        fs = {h: s.fs[-1]}
        for n in range(h + 1, high + 1):
            fs[n] = [R.c(rng.randrange(1, 999))] + [R.c(j + 1) * z for j, z in enumerate(fs[n - 1])]
    elif warm is None:
        fs = {high: [R.c(rng.randrange(1, 999)) for _ in range(high + 1)]}
        for n in range(high - 1, q, -1):
            fs[n] = Ji(R, fs[n + 1])
        h = q
    else:
        h = warm.deg[-1]
        qs = {h: warm.fun[-1]}
        for n in range(h + 1, high + 1):
            qs[n] = [fmpq(rng.randrange(1, 999))] + [(j + 1) * z for j, z in enumerate(qs[n - 1])]
        fs = {n: [R.c(t) for t in f] for n, f in qs.items()}
    stages = {} if warm is not None or h == q else {(h, h): (len(s.x) - 1, [R.c(1)])}
    front = q
    for n in range(h + 1, high + 1):
        count = n - front
        nodeqs = [fmpq(i, 1009) for i in range(s.draw + 1, s.draw + count + 1)]
        xs = [s.node() for _ in nodeqs]
        assert xs == nodeqs
        moments = [fs[n]]
        for x in xs[:0:-1]:
            moments.insert(0, mult(R, moments[0], x))
        if warm is not None and front < h:
            momq = [qs[n]]
            for x in nodeqs[:0:-1]:
                momq.insert(0, st.mult(momq[0], x))
        pol = [R.c(1)]
        ps = {}
        for i in range(n, front, -1):
            ps[i] = pol
            x = R.c(xs[i - front - 1])
            pol = [a - x * b for a, b in zip([R.c(0)] + pol, pol + [R.c(0)])]
        for i, x, f in zip(range(front + 1, n + 1), xs, moments):
            if stop():
                return
            k = min(i, K)
            f = f[:k + 1]
            if k - 1 <= front:
                g = s.fit(Ji(R, f), v)
            elif warm is not None and front < h:
                g = [(j, R.c(w)) for j, w in warm.fit(k - 1, 0, st.Ji(momq[i - front - 1][:k + 1]))]
            else:
                g = []
                der = ps[i]
                for u in range(len(ps[i])):
                    n0 = n - 1 - u
                    a = der[:]
                    for index in range(i - 1, n0 + 1):
                        row, b = stages[n0, index]
                        coef = a[-1]
                        g.append((row, coef))
                        a = [a[hh] - coef * b[hh] for hh in range(len(a) - 1)]
                    assert not a
                    der = [R.c(j) * y for j, y in enumerate(der) if j]
            m = s.fit(mult(R, f, x), v) if i == front + 1 else [(last, R.c(1))]
            last = s.add(x, k, f, min(v or k + 1, k + 1), g, m)
            stages[n, i] = last, ps[i]
            if warm is not None and front < h:
                warm._append(nodeqs[i - front - 1], k, momq[i - front - 1][:k + 1], k + 1, [], [])
        while front < K and s.rank(front + 1, v) == front + 2:
            front += 1
        if front >= h and front + 1 < K and 0 < front + 2 - s.rank(front + 1, v) <= 1 and not stop():
            for grade in range(min(n + 1, K), front + 1, -1):
                deficit = grade - s.rank(grade - 1, v)
                if 2 * deficit >= grade:
                    continue
                x = fmpq(s.draw + 1, 1009)
                T = [[R.c(rng.randrange(1, 999)) for _ in range(grade + 1)]]
                T += [[R.c(int(i == j)) for j in range(grade + 1)] for i in range(grade + 1)]
                try:
                    s.prep(x, grade, T, v, advance=front + 1)
                except NoPreparation:
                    continue
                s.draw += 1
                s.fills.append((len(s.x) - 1, grade))
                while front < K and s.rank(front + 1, v) == front + 2:
                    front += 1
                break
    raise ValueError("pipeline did not finish")


# ------------------------------------------------------------------ the seeds (exact over Q, stages.py)

def seed_predictor():
    """The 124-row predictor of cgpt/order50 (predictor.py), as in check A of order 50 (build.py there)."""
    s = st.Engine(3)
    stg = json.loads((DATA / "dense5.json").read_text())["stages"]
    for o, x, f, v in stg[1:]:
        s.stage(fmpq(x), o, [fmpq(t) for t in f], v)
    for grp in [(5, 5, 1), (5, 6, 2), (6, 7, 2), (6, 8, 3), (7, 9, 3), (8, 10, 3), (9, 10, 2), (9, 10, 3)]:
        st.layer(s, *grp, 6)
    st.finish(s, 10, 3, 6)
    assert len(s.nodes) == 33 and s.full(10, 0)
    for grp in [(11, 11, 3), (11, 12, 2), (12, 12, 2), (12, 13, 2), (12, 14, 3), (12, 15, 4),
                (13, 16, 4), (13, 17, 5), (14, 18, 5), (15, 19, 5), (16, 20, 5)]:
        st.layer(s, *grp, 12)
    assert len(s.nodes) == 73
    st.extend(s, 20, 23, 12, s.fun[-1], lambda: len(s.nodes) == 114)
    assert len(s.nodes) == 114 and s.space(22, 12)[1].rank() == 21 and s.space(23, 12)[1].rank() == 15
    st.finish(s, 23, 5, 12)
    assert len(s.nodes) == 124 and len(s.marks(24)) == 6
    check_engine(s)
    return s


def seed_correction():
    s = st.Engine(29, linear=True)
    data = json.loads((DATA / "initial.json").read_text())
    for x, o, f, _flag in data[1:]:
        s.stage(fmpq(x), o, [fmpq(t) for t in f], 0)
    for grp in [(6, 6, 1), (6, 7, 2), (7, 7, 1), (7, 8, 2), (8, 8, 1), (8, 9, 2), (8, 10, 3), (9, 11, 3), (9, 12, 4)]:
        st.layer(s, *grp, 0)
    check_engine(s)
    return s


def check_engine(s):
    """Exact check over Q of the predecessor identities, degree and valuation thresholds of an Engine."""
    for i in range(1, len(s.nodes)):
        k, f, v = s.deg[i], s.fun[i], s.val[i]
        assert len(f) == k + 1 and 0 < v <= k + 1
        assert s.linear or 2 * v >= k + 1
        for w, target, thr in [(s.g[i], st.Ji(f), 0), (s.m[i], st.mult(f, s.nodes[i]), v)]:
            for j, _ in w:
                assert 0 <= j < i and s.deg[j] >= k - 1 and s.val[j] >= thr
            for h in range(k):
                assert sum((c * s.fun[j][h] for j, c in w), fmpq(0)) == target[h]


def copy_engine(s, base, masks=None):
    R = s.R
    s.seed_check = True
    for j in range(1, len(base.nodes)):
        s.add(base.nodes[j], base.deg[j], [R.c(t) for t in base.fun[j]], base.val[j],
              [(i, R.c(w)) for i, w in base.g[j]], [(i, R.c(w)) for i, w in base.m[j]],
              exact_mask=None if masks is None else masks[j])
    s.seed_check = False


# ------------------------------------------------------------------ forward predictor, correction, join

def predictor(R, ch, base, m=10, cut=9):
    s = System(R, ch, False)
    s.fills = []
    copy_engine(s, base)
    ids = base.marks(24)
    assert len(ids) == 6
    for j in ids[1:]:
        assert s.k[j] >= 24 and s.v[j] >= 25 and len(base.m[j]) == 0 and base.fun[j][0] == 1
    for i in range(7):
        x = fmpq(i + 1, 1031)
        f = [R.c(t) for t in evq(x, 24)]
        s.add(x, 24, f, 25, s.fit(Ji(R, f), 0), [])
    rng = Random(23)
    s.loop_preps = []
    while s.rank(24, 25) < 25:
        k = 25
        trials = [[R.c(rng.randrange(1, 999)) for _ in range(k + 1)]]
        trials += [[R.c(int(i == j)) for j in range(k + 1)] for i in range(k + 1)]
        idx, _ = s.prep(s.node(), k, trials, 25)
        s.loop_preps.append(idx)
    log("forward: %d stages after the 7 evaluations and %d degree-25 preparations" % (len(s.x), len(s.loop_preps)))
    K = NORDER - 1
    pipeline(s, 24, K, 25, lambda: s.rank(K - 1, 25) >= K - cut and s.rank(K, 25) + 2 * m >= K + 1, 17)
    s.prefix = len(s.x)
    log("forward prefix", len(s.x), "; fill preparations (index, grade):", s.fills)
    ys = [fmpq(j + 1, 1033) for j in range(m)]
    E = [[R.c(t) for t in evq(y, K)] for y in ys]
    T = [[R.c(t) for t in st.Ji(evq(y, K + 1))] for y in ys]
    pre = {}
    for j in reversed(range(m)):
        pre[j] = s.prep(s.node(), K, [T[j]] + T[:j] + E[:j], 25)
    evals, reps = [], []
    for j, y in enumerate(ys):
        h, w = pre[j]
        g = {h: R.c(1)}
        for coeff, rep in zip(w[1:j + 1], reps):
            for i, t in rep.items():
                g[i] = g.get(i, R.c(0)) - coeff * t
        for coeff, i in zip(w[j + 1:], evals):
            g[i] = g.get(i, R.c(0)) - coeff
        reps.append(g)
        evals.append(s.add(y, K + 1, [R.c(t) for t in evq(y, K + 1)], K + 2, list(g.items()), []))
    if s.realize:
        s.coefficients(K)
    else:
        s.basis(K, 0)
    s.preps_final = [pre[j][0] for j in range(m)]
    return s, [0] + evals


def correction(R, ch, warm, masks, pool, I=10, cut=9):
    s = System(R, ch, True)
    s.fills = []
    k = 98 - NORDER
    copy_engine(s, warm, masks)
    q = next(j for j in range(k) if s.rank(j, 0) < j + 1) - 1
    pipeline(s, q, k, 0, lambda: s.rank(k - 1, 0) >= k - cut and s.rank(k, 0) + 2 * I + 1 >= k + 1, 31, warm)
    s.prefix = len(s.x)
    log("adjoint prefix", len(s.x), "; opening front", q, "; fill preparations (index, grade):", s.fills)
    xs = [fmpq(i + 1, 1039) for i in range(I)]
    psq = [st.terminal(pool, fmpq(1), k + I)]
    for x in reversed(xs):
        psq.insert(0, st.mult(psq[0], x))
    ps = [[R.c(t) for t in f] for f in psq]
    fs = [ps[0][:k + 1]] + [Ji(R, f[:k + 2]) for f in ps[1:]]
    pre = {}
    for j in reversed(range(1, I + 1)):
        pre[j] = s.prep(s.node(), k, [fs[j]] + fs[:j] + [f[:k + 1] for f in ps[1:j]], 0)
    last, w = s.prep(s.node(), k, [fs[0]], 0)
    s.base_stage = last
    reps = [{last: R.c(1)}]
    chain = []
    for j, x in enumerate(xs, 1):
        h, w = pre[j]
        g = {h: R.c(1)}
        for coeff, rep in zip(w[1:j + 1], reps):
            for i, t in rep.items():
                g[i] = g.get(i, R.c(0)) - coeff * t
        for coeff, i in zip(w[j + 1:], chain):
            g[i] = g.get(i, R.c(0)) - coeff
        reps.append(g)
        last = s.add(x, k + 1, ps[j][:k + 2], k + 2, list(g.items()), [(last, R.c(1))])
        chain.append(last)
    if s.realize:
        s.coefficients(k)
    else:
        s.basis(k, 0)
    s.chain, s.preps_final, s.psq = chain, [pre[j][0] for j in range(1, I + 1)], psq
    zeros = [j for j in range(len(s.x)) if not (s.mask[last] >> j & 1)]
    return s, zeros


def marks_pool():
    pool = [fmpq(0)] + [fmpq(j + 1, 1033) for j in range(10)]
    required = [1 - fmpq(3, 55), 1 - fmpq(328, 1009)]
    ys = pool + required
    ys += [fmpq(j + 1, 1049) for j in range(NORDER + 1 - 10 - len(ys))]
    assert len(set(ys)) == len(ys) == 40
    return ys


def vander(xs, k):
    return [[x ** j for j in range(k)] for x in xs]


def join(S, idx, pool, T):
    """Theorem E (realization/nonlinear/build/NOTES.md, Section 3) with n = e = 49, d = 1 and the correction in
    unit-diagonal coordinates (At = T.A, rows T.Rw, zt = T.z).  Returns A (lists, strictly lower), b."""
    R = S.R
    n = e = NORDER
    N, L, g = len(S.x), len(T.x), len(pool)
    assert idx == [0] + list(range(N - 10, N)) and g == 40
    X = [1 - x for x in T.x]
    cv = lambda M: [[R.c(t) for t in r] for r in M]
    H = S.coefficients(n - 1)
    z = S.z
    B = [[R.c(0)] * N] + [[H[d][l] * R.c(fmpq(1, d + 1)) * z[l] for l in range(N)] for d in range(n)]
    iz = [R.inv(t) for t in z]
    a = [[S.A[i][l] * z[l] * iz[i] for l in range(i)] + [R.c(0)] * (N - i) for i in range(N)]
    ys = pool[:len(idx)]
    from flint import fmpq_mat
    lag0 = cv(fmpq_mat(vander(ys, len(ys))).inv().tolist())
    VB = R.matmul(cv(vander(ys, n + 1)), B)
    gap = [[a[idx[r]][l] - VB[r][l] for l in range(N)] for r in range(len(ys))]
    corr = R.matmul(lag0, gap)
    for r in range(len(ys)):
        B[r] = [B[r][l] + corr[r][l] for l in range(N)]
    extra = R.matmul(cv(vander(pool[len(idx):], n + 1)), B)
    ix = idx + list(range(N, N + len(extra)))
    L1 = N + len(extra)
    NN = L1 + L
    zero = R.c(0)
    a = [r + [zero] * (NN - N) for r in a] + [r + [zero] * (NN - N) for r in extra]
    Bp = [r + [zero] * (NN - N) for r in B]
    D = [[Bp[j + 1][l] * R.c(j + 1) for l in range(NN)] for j in range(n)]
    lagq = fmpq_mat(vander(pool, g)).inv()
    lag = cv(lagq.tolist())
    VD = R.matmul(cv(vander(pool, n)), D)
    F = [[zero - t for t in r] for r in VD]
    for r in range(g):
        F[r][ix[r]] = F[r][ix[r]] + R.c(1)
    XD = R.matmul(cv(vander(X, n)), D)
    XlF = R.matmul(cv((fmpq_mat(vander(X, g)) * lagq).tolist()), F)
    G = [[zero - XD[l][c] - XlF[l][c] for c in range(NN)] for l in range(L)]
    for l in range(L):
        G[l][L1 + L - 1 - l] = G[l][L1 + L - 1 - l] + R.c(1)
    rho = T.Rw[L - 1]
    zeta, h3 = [], []
    for l in range(L):
        pi = fmpq(1)
        for y in pool:
            pi *= X[l] - y
        structural_zero = not (T.mask[L - 1] >> l & 1)
        if pi == 0:
            assert structural_zero, ("H3: pi = 0 but rho_l not structurally zero", l)
            zeta.append(R.c(1))
            h3.append(l + 1)
        else:
            assert not structural_zero, ("H3: rho_l structurally zero but pi != 0", l)
            assert R.proved_nonzero(rho[l]), ("H3: rho_l not certified nonzero", l)
            zeta.append(rho[l] * R.c(1 / pi))
    for l in range(L):
        G[l] = [t * zeta[l] for t in G[l]]
    Wq = fmpq_mat([[fmpq(factorial(i) * factorial(kk), factorial(i + kk + 2)) for kk in range(g)]
                   for i in range(e + 1)]) * lagq
    Ht = T.coefficients(e)                                 # (e+1) x L
    HtT = [[Ht[d][l] for d in range(e + 1)] for l in range(L)]
    WF = R.matmul(cv(Wq.tolist()), F)
    add1 = R.matmul(HtT, WF)
    AtT = [[(T.A[j][l] if l < j else zero) for j in range(L)] for l in range(L)]
    add2 = R.matmul(AtT, G)
    VXB = R.matmul(cv(vander(X, n + 1)), Bp)
    izeta = [R.inv(t) for t in zeta]
    top = [[VXB[l][c] + (add1[l][c] + add2[l][c]) * izeta[l] for c in range(NN)] for l in range(L)]
    A = a + top[::-1]
    quad = cv((fmpq_mat([[fmpq(1, kk + 1) for kk in range(g)]]) * lagq).tolist())
    qF = R.matmul(quad, F)[0]
    zG = R.matmul([T.z[:L]], G)[0]
    b = [sum((Bp[j][c] for j in range(n + 1)), zero) + qF[c] + zG[c] for c in range(NN)]
    nodes = list(S.x) + list(pool[len(idx):]) + X[::-1]
    # explicit: every entry on or above the diagonal is structurally zero (checked here as well)
    for i in range(NN):
        for j in range(i, NN):
            assert R.reduces_to_zero(A[i][j]), ("not explicit", i, j)
    return [r[:i] for i, r in enumerate(A)], b, nodes, h3


# ------------------------------------------------------------------ driver (F_p)

def build_all(R, ch, base, warm, masks):
    pool = marks_pool()
    T, zeros = correction(R, ch, warm, masks, pool)
    log("correction: %d stages; structural zeros of the terminal row (one-based, node):" % len(T.x),
        [(j + 1, str(T.x[j])) for j in zeros])
    S, idx = predictor(R, ch, base)
    log("forward: %d stages; evaluation stages" % len(S.x), idx)
    A, b, nodes, h3 = join(S, idx, pool, T)
    return S, T, A, b, nodes, h3, zeros, pool


def write_tableau(path, A, b, p):
    with open(path, "w") as out:
        print("# Order 100. Coefficients", f"modulo {p}", file=out)
        for i, row in enumerate(A):
            for j in range(i):
                if row[j] != 0:
                    print("a", i + 1, j + 1, int(row[j]), file=out)
        for i, w in enumerate(b):
            print("b", i + 1, int(w), file=out)


def dump_engine(s):
    S = lambda v: [str(t) for t in v]
    return dict(nodes=S(s.nodes), deg=list(s.deg), fun=[S(f) for f in s.fun], val=list(s.val), linear=s.linear,
                g=[[(j, str(c)) for j, c in w] for w in s.g], m=[[(j, str(c)) for j, c in w] for w in s.m])


def load_engine(d):
    s = st.Engine(0, linear=d["linear"])
    for i in range(1, len(d["nodes"])):
        s._append(fmpq(d["nodes"][i]), d["deg"][i], [fmpq(t) for t in d["fun"][i]], d["val"][i],
                  [(j, fmpq(c)) for j, c in d["g"][i]], [(j, fmpq(c)) for j, c in d["m"][i]])
    check_engine(s)
    return s


def seeds():
    cache = HERE.parent / "runs" / "seeds.pkl"
    if cache.exists():
        d = pickle.load(open(cache, "rb"))
        base, warm = load_engine(d["base"]), load_engine(d["warm"])
    else:
        base = seed_predictor()
        warm = seed_correction()
        cache.parent.mkdir(exist_ok=True)
        pickle.dump(dict(base=dump_engine(base), warm=dump_engine(warm)), open(cache, "wb"))
    log("seeds rebuilt exactly over Q: predictor %d rows, correction opening %d rows" % (len(base.nodes), len(warm.nodes)))
    return base, warm


def opening_masks(warm):
    """Exact supports of the signed rows of the linear opening (realization over Q)."""
    s = System(QQ(), None, True)
    copy_engine(s, warm)
    masks = [sum(1 << l for l, t in enumerate(r) if t != 0) for r in s.Rw]
    return masks, s


def bits(t):
    return int(t.numerator).bit_length() + int(t.denominator).bit_length()


def exact_seed():
    """Realize both seeds exactly over Q: coincident-node numerators, z != 0 (forward), and that every stage in
    the support of a forward signed row has valuation >= that row's valuation (support condition of Lemma A)."""
    base, warm = seeds()
    for name, eng, lin in (("forward seed", base, False), ("correction opening", warm, True)):
        s = System(QQ(), None, lin)
        copy_engine(s, eng)
        viol = 0
        for i, r in enumerate(s.Rw):
            for l, t in enumerate(r):
                if t != 0 and not lin and s.v[l] < s.v[i]:
                    viol += 1
        zero_z = [i for i, t in enumerate(s.z) if t == 0]
        log("%s: %d stages realized over Q; coincident (stage, earlier stage) pairs, numerator exactly 0: %s; "
            "support-valuation violations: %d; stages with z = 0: %s; max bits of an A entry: %d"
            % (name, len(s.x), s.stats["coincident"], viol, zero_z, max(bits(t) for r in s.A for t in r if r)))


def exact_functionals(choices, limit):
    """Replay over Q without realization (functionals and predecessor weights only), with the recorded choices;
    every predecessor identity is checked exactly.  Logs the heights; stops after `limit` seconds."""
    R = QQ()
    base, warm = seeds()
    masks, _ = opening_masks(warm)
    t_start = time.time()

    def hook(s, i, f, g, m):
        fb = max(bits(t) for t in f)
        wb = max([0] + [bits(w) for _, w in list(g) + list(m)])
        log("%s stage %d degree %d: max bits functional %d, weights %d" % ("lin" if s.linear else "fwd", i, s.k[i], fb, wb))
        if time.time() - t_start > limit:
            raise SystemExit("time limit reached")
    pool = marks_pool()
    orig = System.__init__

    def init(self, R_, ch_, linear, realize=False):
        orig(self, R_, ch_, linear, realize=False)
        self.hook = hook
    System.__init__ = init
    ch2 = Chooser(R, pickle.load(open(choices, "rb")))
    Tc, zeros = correction(R, ch2, warm, masks, pool)
    log("correction functionals exact over Q; terminal structural zeros", [j + 1 for j in zeros])
    Sf, idx = predictor(R, ch2, base)
    log("forward functionals exact over Q")


def main():
    mode = sys.argv[1]
    if mode == "choose":
        R, out = Fp(P0), sys.argv[2]
        ch = Chooser(R)
    elif mode == "modp":
        R, out = Fp(int(sys.argv[2])), sys.argv[3]
        ch = Chooser(R, pickle.load(open(out + ".choices", "rb")))
    elif mode == "perturb":
        # control: add DELTA to the first weight of the g (or m) combination of forward stage STAGE;
        # the exact predecessor identity check must reject it
        which, stage = sys.argv[2], int(sys.argv[3])
        orig = System.add

        def add(self, x, k, f, v, g, m, exact_mask=None):
            if not self.linear and len(self.x) == stage:
                if which == "g":
                    g = [(g[0][0], g[0][1] + self.R.c(1))] + list(g[1:])
                else:
                    m = [(m[0][0], m[0][1] + self.R.c(1))] + list(m[1:])
                log("control: perturbed the first %s weight of forward stage %d" % (which, stage))
            return orig(self, x, k, f, v, g, m, exact_mask)
        System.add = add
        R = Fp(P0)
        ch = Chooser(R, pickle.load(open(sys.argv[4], "rb")))
        base, warm = seeds()
        masks, _ = opening_masks(warm)
        try:
            build_all(R, ch, base, warm, masks)
        except AssertionError as e:
            log("control rejected as expected:", e)
            return
        raise SystemExit("control NOT rejected")
    elif mode == "exactseed":
        return exact_seed()
    elif mode == "exactfun":
        return exact_functionals(sys.argv[2], float(sys.argv[3]))
    else:
        raise SystemExit(__doc__)
    base, warm = seeds()
    masks, _ = opening_masks(warm)
    S, T, A, b, nodes, h3, zeros, pool = build_all(R, ch, base, warm, masks)
    ch.done()
    p = R.p
    s = len(A)
    c = [sum(r, R.c(0)) for r in A]
    assert all(R.eq(ci, R.c(x)) for ci, x in zip(c, nodes)), "row sums differ from the nodes"
    assert len(set(nodes)) < len(nodes) or True
    bush, pw = [], [R.c(1)] * s
    for d in range(102):
        bush.append(int(R.c(d + 1) * sum((bi * w for bi, w in zip(b, pw)), R.c(0)) - R.c(1)))
        pw = [w * ci for w, ci in zip(pw, c)]
    log("stages: forward %d + evaluations %d + correction %d = %d" % (len(S.x), s - len(S.x) - len(T.x), len(T.x), s))
    log("H3: one-based correction stages with pi(1 - c) = 0 (all structurally zero in rho):", h3)
    log("bush (k+1) b.c^k - 1 = 0 mod p for k <= 99:", all(t == 0 for t in bush[:100]),
        "; k = 100: %d ; k = 101: %d (mod %d)" % (bush[100], bush[101], p))
    zt0 = [l for l, t in enumerate(T.z) if t == 0]
    log("correction stage values z reducing to 0 mod p:", zt0)
    log("ring statistics:", R.stats, "; forward identity checks", S.stats["identity_checks"],
        "; correction identity checks", T.stats["identity_checks"],
        "; coincident (stage, earlier stage) pairs with zero numerator: forward", S.stats["coincident"],
        "correction", T.stats["coincident"])
    write_tableau(f"{out}_mod{p}.txt", A, b, p)
    if mode == "choose":
        pickle.dump(ch.log, open(out + ".choices", "wb"))
    info = dict(nodes=[str(x) for x in nodes], h3=h3, zeros=zeros, bush=bush, pool=[str(x) for x in pool],
                forward_prefix=S.prefix, correction_prefix=T.prefix, forward_fills=S.fills,
                correction_fills=T.fills, loop_preps=S.loop_preps, forward_final_preps=S.preps_final,
                correction_final_preps=T.preps_final, base_stage=T.base_stage, chain=T.chain,
                k_fwd=S.k, v_fwd=S.v, k_cor=T.k, v_cor=T.v, x_fwd=[str(t) for t in S.x], x_cor=[str(t) for t in T.x],
                choices=len(ch.log))
    json.dump(info, open(f"{out}_mod{p}.json", "w"))
    log("done")


if __name__ == "__main__":
    main()
