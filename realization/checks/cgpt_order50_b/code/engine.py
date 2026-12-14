"""Own reimplementation of the stage-data recipe of cgpt/order50 (predictor and correction).

Written for check B from the README and from reading (not running or importing) the code in
cgpt/order50/.  Its only job is to regenerate the same signed-stage data
    (node x, degree k, moment row f on P_k, valuation bound v, g-combination, m-combination)
from the same seeds (3 for the predictor, 29 for the correction) and the seed files
dense5.json and initial.json (read as data).  Nothing in the proof depends on how these data
were found: verify.py checks every identity they must satisfy.  What depends on reproducing
the same random choices is only the comparison with the decimal file.

Conventions (as in the recipe): a functional on P_k is the list of its moments
nu(t^0), ..., nu(t^k); a polynomial is its coefficient list in increasing degree.
Stage 0 is the origin (U = y0).  A "space(k, v)" consists of the stages with degree >= k and
valuation bound >= v; a fit expresses a functional on P_k in the lexicographically first basis
of the truncated moment rows of that space (this is canonical, so caching does not matter).

Usage: python3 engine.py predictor.json correction.json DATA_DIR
"""
import json
import sys
from random import Random

from flint import fmpq as Q, fmpq_mat as Mat


class Missing(Exception):
    pass


# ---------- elementary operations on functionals and polynomials ----------

def Jf(f):
    """Functional nu -> nu(J .): moments nu(t^{i+1})/(i+1)."""
    return [f[i + 1] / (i + 1) for i in range(len(f) - 1)]


def tmul(f, x):
    """Functional nu -> nu((t-x) .)."""
    return [f[i + 1] - x * f[i] for i in range(len(f) - 1)]


def evf(x, k):
    return [x ** i for i in range(k + 1)]


def Jp(u):
    """Polynomial integration from 0."""
    return [Q(0)] + [u[j] / (j + 1) for j in range(len(u))]


def pmul(a, b):
    r = [Q(0)] * (len(a) + len(b) - 1)
    for i, s in enumerate(a):
        if s:
            for j, t in enumerate(b):
                r[i + j] += s * t
    return r


def pair(poly, f):
    """f applied to poly (zip truncation, as in the recipe's dot)."""
    return sum((a * b for a, b in zip(poly, f)), Q(0))


def pad(v, n):
    return list(v) + [Q(0)] * (n - len(v))


def kernel(rows, n):
    """Canonical basis of {x in Q^n : r.x = 0 for all rows}, from the reduced row echelon form.
    With no rows: the unit vectors."""
    if not rows:
        return [[Q(int(i == j)) for i in range(n)] for j in range(n)]
    R, r = Mat(rows).rref()
    piv = []
    for i in range(r):
        piv.append(next(j for j in range(n) if R[i, j] != 0))
    out = []
    for j in range(n):
        if j in piv:
            continue
        x = [Q(int(i == j)) for i in range(n)]
        for a, c in enumerate(piv):
            x[c] = -R[a, j]
        out.append(x)
    return out


def first_basis(rows):
    """Indices of the lexicographically first maximal independent subset of rows."""
    if not rows:
        return []
    R, r = Mat(rows).transpose().rref()
    n = len(rows)
    return [next(j for j in range(n) if R[i, j] != 0) for i in range(r)]


# ---------- the system of signed stages ----------

class System:
    def __init__(self, seed, linear=False):
        self.rng = Random(seed)
        self.linear = linear
        self.x, self.k, self.f, self.v, self.g, self.m = [], [], [], [], [], []
        # origin: evaluation at 0 of (formal) degree 32, valuation bound 33
        self._add(Q(0), 32, evf(Q(0), 32), 33, None, None)

    def _add(self, x, k, f, v, g, m):
        self.x.append(x); self.k.append(k); self.f.append(f); self.v.append(v)
        self.g.append(g); self.m.append(m)

    def ids(self, k, v):
        return [i for i in range(len(self.k)) if self.k[i] >= k and self.v[i] >= v]

    def fit(self, k, v, target):
        ids = self.ids(k, v)
        rows = [self.f[i][:k + 1] for i in ids]
        basis = first_basis(rows)
        if not basis:
            if any(t != 0 for t in target):
                raise Missing()
            return []
        M = Mat([rows[i] for i in basis])                  # r x (k+1)
        R, r = M.rref()
        cols = [next(j for j in range(k + 1) if R[i, j] != 0) for i in range(r)]
        S = Mat([[M[i, j] for j in cols] for i in range(r)])  # r x r, invertible
        w = Mat([[target[j] for j in cols]]) * S.inv()
        w = [w[0, i] for i in range(r)]
        # verify the full identity (fail if target is not in the row space)
        for j in range(k + 1):
            if sum((w[i] * M[i, j] for i in range(r)), Q(0)) != target[j]:
                raise Missing()
        return [(ids[basis[i]], w[i]) for i in range(r) if w[i] != 0]

    def full(self, k, v):
        rows = [self.f[i][:k + 1] for i in self.ids(k, v)]
        return len(first_basis(rows)) == k + 1

    def U(self, k, v):
        return kernel([self.f[i][:k + 1] for i in self.ids(k, v)], k + 1)

    def node(self):
        while True:
            x = Q(self.rng.randint(1, 988), 997)
            if x not in self.x:
                return x

    def new_nodes(self, w):
        xs = []
        while len(xs) < w:
            x = self.node()
            if x not in xs:
                xs.append(x)
        return xs

    def stage(self, x, k, f, vmin=0, previous=False):
        assert len(f) == k + 1
        g = self.fit(k - 1, 0, Jf(f))
        t = tmul(f, x)
        if previous:
            assert t == self.f[-1][:k] and self.v[-1] >= vmin
            m = [(len(self.k) - 1, Q(1))]
        else:
            m = self.fit(k - 1, vmin, t) if any(s != 0 for s in t) else []
        v = min([k + 1] + [self.v[i] for i, _ in m])
        assert self.linear or 2 * v >= k + 1
        self._add(x, k, f, v, g, m)

    def front(self):
        return next(k for k in range(35) if not self.full(k, 0)) - 1

    def marks(self, k):
        return [i for i, v in enumerate(self.v) if v >= k + 1]

    # ---------- the steps of the recipe ----------

    def layer(self, start, cap, w, vmin):
        xs = self.new_nodes(w)
        p = [[Q(1)]]
        for x in xs[::-1]:
            p.insert(0, pmul([-x, Q(1)], p[0]))
        o = [min(start + i, cap) for i in range(w)]
        width = max(k + w - i for i, k in enumerate(o))
        C = [pmul(u, p[0]) for u in self.U(start - 1, vmin)]
        for i, k in enumerate(o):
            C.extend(pmul(Jp(u), p[i + 1]) for u in self.U(k - 1, 0))
        N = kernel([pad(c, width) for c in C], width)
        if len(N) < 2:
            raise Missing(('layer', start, cap, w))
        weights = [Q(self.rng.randrange(1, 19)) for _ in N]
        psi = [sum((a * z[j] for a, z in zip(weights, N)), Q(0)) for j in range(width)]
        for i, (x, k) in enumerate(zip(xs, o)):
            f = [pair(p[i + 1], psi[j:]) for j in range(k + 1)]
            self.stage(x, k, f, vmin, i > 0)

    def prepare(self, k, m, ys, vmin):
        x = self.node()
        E = [evf(y, k) for y in ys[:m - 1]]
        ints = [Jf(evf(y, k + 1)) for y in ys[:m]]
        T = ints + E
        tests = [Jp(u) for u in self.U(k - 1, 0)]
        tests += [pmul([-x, Q(1)], u) for u in self.U(k - 1, vmin)]
        C = [[pair(v, t) for t in T] for v in tests]
        N = kernel(C, len(T))
        if not N:
            raise Missing(('prep', m))
        coeff = [sum(((i + 1) * z[j] for i, z in enumerate(N)), Q(0)) for j in range(len(T))]
        if coeff[m - 1] == 0:
            raise Missing(('prep', m))
        f = [sum((coeff[a] * T[a][j] for a in range(len(T))), Q(0)) / coeff[m - 1]
             for j in range(k + 1)]
        self.stage(x, k, f, vmin)

    def finish(self, K, ngood, vmin):
        ys = self.new_nodes(ngood)
        for m in range(ngood, 0, -1):
            self.prepare(K, m, ys, vmin)
        for y in ys:
            self.stage(y, K + 1, evf(y, K + 1), vmin)
        while not self.full(K, vmin):
            self.stage(self.node(), K, [Q(self.rng.randrange(1, 97), 101) for _ in range(K + 1)], vmin)

    def extend(self, h, K, threshold, prev, nstop):
        for n in range(h + 1, K + 12):
            nu = [Q(self.rng.randrange(1, 19))] + [(j + 1) * v for j, v in enumerate(prev)]
            fr = next(k - 1 for k in range(K + 2) if not self.full(k, threshold))
            xs = self.new_nodes(n - min(fr, K - 1))
            fs = [nu]
            for x in reversed(xs[1:]):
                fs.insert(0, tmul(fs[0], x))
            for i, (x, fn) in enumerate(zip(xs, fs)):
                if len(self.k) == nstop:
                    return
                k = min(fr + 1 + i, K)
                self.stage(x, k, fn[:k + 1], threshold, i > 0)
            prev = nu

    def pipe_terminal(self, q, e, I, eta):
        hi = e + I
        fs = {hi: eta[:hi + 1]}
        for n in range(hi - 1, q, -1):
            fs[n] = Jf(fs[n + 1])
        fr = q
        for n in range(q + 1, hi + 1):
            if n == hi:
                fr = min(fr, e - 1)
            xs = self.new_nodes(n - fr)
            F = [fs[n]]
            for x in reversed(xs[1:]):
                F.insert(0, tmul(F[0], x))
            for j, (x, f) in enumerate(zip(xs, F)):
                i = fr + 1 + j
                o = min(i, e + (n == hi))
                self.stage(x, o, f[:o + 1], 0, j > 0)
            while fr < e and self.full(fr + 1, 0):
                fr += 1
        return fr == e


def eta_moments(nodes, d, high):
    """eta(t^j) = d^{-j} int_0^1 pi(1-s) s^j ds, pi(t) = prod (t - x)."""
    W = [Q(1)]                     # coefficients of pi(1-s) in s
    for x in nodes:
        v = [a * (1 - x) for a in W] + [Q(0)]
        for j, b in enumerate(W):
            v[j + 1] -= b
        W = v
    return [sum((w / (i + j + 1) for j, w in enumerate(W)), Q(0)) / d ** i for i in range(high + 1)]


SCALE = Q(23, 25)
DEGREE = 24
CHAIN = 5
ZERO_NODES = [Q(3, 55), *[Q(i, 997) for i in (933, 140, 447, 155, 298, 938)],
              *[Q(i, 991) for i in (1, 5, 9)]]


def predictor(datadir):
    s = System(3)
    data = json.load(open(f'{datadir}/dense5.json'))
    for o, x, f, v in data['stages'][1:]:
        s.stage(Q(x), o, [Q(t) for t in f], v)
    for grp in [(5, 5, 1), (5, 6, 2), (6, 7, 2), (6, 8, 3), (7, 9, 3), (8, 10, 3), (9, 10, 2), (9, 10, 3)]:
        s.layer(*grp, 6)
    s.finish(10, 3, 6)
    assert len(s.k) == 33 and s.full(10, 0)
    for grp in [(11, 11, 3), (11, 12, 2), (12, 12, 2), (12, 13, 2), (12, 14, 3), (12, 15, 4),
                (13, 16, 4), (13, 17, 5), (14, 18, 5), (15, 19, 5), (16, 20, 5)]:
        s.layer(*grp, 12)
    assert len(s.k) == 73
    s.extend(20, 23, 12, s.f[-1], 114)
    assert len(s.k) == 114
    s.finish(23, 5, 12)
    assert len(s.k) == 124 and len(s.marks(24)) == 6
    return s


def correction(pool, datadir):
    s = System(29, linear=True)
    data = json.load(open(f'{datadir}/initial.json'))
    for x, o, f, _ in data[1:]:
        s.stage(Q(x), o, [Q(t) for t in f], 0)
    s.layer(6, 6, 1, 0)
    s.layer(6, 7, 2, 0)
    eta = eta_moments(pool, SCALE, DEGREE + CHAIN)
    s.pipe_terminal(s.front(), DEGREE, CHAIN, eta)
    assert len(s.k) == 125
    for x in ZERO_NODES[-3:]:
        ker = s.U(DEGREE - 1, 0)
        free = kernel([Jp(u) for u in ker] + [pmul([-x, Q(1)], u) for u in ker], DEGREE + 1)
        w = [Q(s.rng.randint(1, 907), 911) for _ in free]
        s.stage(x, DEGREE, [sum((a * z[j] for a, z in zip(w, free)), Q(0)) for j in range(DEGREE + 1)])
    assert len(s.k) == 128 and s.full(DEGREE, 0)
    return s


def dump(s):
    def sp(c):
        return None if c is None else [[j, str(w)] for j, w in c]
    return [{'x': str(s.x[i]), 'k': s.k[i], 'f': [str(t) for t in s.f[i]], 'v': s.v[i],
             'g': sp(s.g[i]), 'm': sp(s.m[i])} for i in range(len(s.k))]


if __name__ == '__main__':
    import time
    t0 = time.time()
    P = predictor(sys.argv[3])
    print('predictor stages', len(P.k), 'marks', P.marks(24), 'time %.1f' % (time.time() - t0), flush=True)
    pool = [P.x[j] for j in P.marks(24)]
    pool += [1 - SCALE * x for x in ZERO_NODES] + [Q(i, 83) for i in (4, 7, 10, 13)]
    assert pool[0] == 0 and len(set(pool)) == len(pool) == 20
    C = correction(pool, sys.argv[3])
    print('correction stages', len(C.k), 'time %.1f' % (time.time() - t0), flush=True)
    json.dump({'stages': dump(P), 'pool': [str(x) for x in pool]}, open(sys.argv[1], 'w'))
    json.dump({'stages': dump(C), 'scale': str(SCALE), 'degree': DEGREE, 'chain': CHAIN,
               'zero_nodes': [str(x) for x in ZERO_NODES]}, open(sys.argv[2], 'w'))
