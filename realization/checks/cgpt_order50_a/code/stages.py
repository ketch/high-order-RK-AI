"""Exact stage engine (Lemma A of realization/nonlinear/build/NOTES.md) over Q.

Written for check A of cgpt/order50 (own code; the claim's code was read, not run or imported).
Every random choice of the claimed recipe is reproduced: Python's random.Random with the same
seeds and the same sequence of calls, and the same canonical linear-algebra choices
(first independent subset of rows in index order; reduced-row-echelon null-space bases).

A signed row R_i (generalized coordinates, R_i[i] = 1) carries a functional f_i on P_{k_i}
(f_i[j] = value on t^j), a degree k_i and a valuation bound v_i.  A stage is added from
(x, k, f) and two combinations of earlier rows:
  g: rows of degree >= k-1 whose functionals restricted to P_{k-1} sum to f(J .)  (k-row),
  m: rows of degree >= k-1, valuation >= vmin, with functionals summing to f((t-x) .).
All solutions are checked exactly (w M == f), also for square systems.
"""
from random import Random
from flint import fmpq as Q, fmpq_mat as Mat


class Missing(Exception):
    pass


def ev(x, k):
    return [x ** i for i in range(k + 1)]


def Ji(f):
    """f(J .): the functional p -> f(integral_0^t p) on P_{k-1}."""
    return [f[i + 1] / (i + 1) for i in range(len(f) - 1)]


def mult(f, x):
    """p -> f((t - x) p) on P_{k-1}."""
    return [f[i + 1] - x * f[i] for i in range(len(f) - 1)]


def Jpoly(u):
    """Coefficients of the integral from 0 of the polynomial u."""
    return [Q(0)] + [u[j] / (j + 1) for j in range(len(u))]


def pmul(a, b):
    r = [Q(0)] * (len(a) + len(b) - 1)
    for i, s in enumerate(a):
        if s == 0:
            continue
        for j, t in enumerate(b):
            r[i + j] += s * t
    return r


def dot(x, y):
    s = Q(0)
    for a, b in zip(x, y):
        s += a * b
    return s


def rref(rows, ncols):
    """Return (R as list of rows, rank, pivot columns) of the matrix with the given rows."""
    if not rows:
        return [], 0, []
    R, r = Mat(rows).rref()
    piv = []
    for i in range(r):
        piv.append(next(j for j in range(ncols) if R[i, j] != 0))
    return [[R[i, j] for j in range(ncols)] for i in range(r)], r, piv


def nullbasis(rows, n):
    """Reduced-row-echelon basis of {x in Q^n : row . x = 0 for all rows}, ordered by free column."""
    R, r, piv = rref(rows, n) if rows else ([], 0, [])
    out = []
    for j in range(n):
        if j in piv:
            continue
        x = [Q(int(i == j)) for i in range(n)]
        for a, c in enumerate(piv):
            x[c] = -R[a][j]
        out.append(x)
    return out


def first_independent(rows, n):
    """Indices of the first maximal independent subset of rows, taken greedily in order."""
    if not rows:
        return []
    cols = [[rows[i][j] for i in range(len(rows))] for j in range(n)]  # transpose
    _, _, piv = rref(cols, len(rows))
    return piv


class Space:
    def __init__(self, rows, n):
        self.n = n
        self.sel = first_independent(rows, n)
        self.M = [rows[i] for i in self.sel]
        self.inv = None
        if self.M:
            _, _, self.cols = rref(self.M, n)
            assert len(self.cols) == len(self.M)

    def rank(self):
        return len(self.sel)

    def fit(self, f):
        assert len(f) == self.n
        if not self.M:
            if any(t != 0 for t in f):
                raise Missing()
            return []
        if self.inv is None:
            self.inv = Mat([[r[j] for j in self.cols] for r in self.M]).inv()
        w = (Mat([[f[j] for j in self.cols]]) * self.inv).tolist()[0]
        for j in range(self.n):   # exact check of the whole identity
            if dot(w, [r[j] for r in self.M]) != f[j]:
                raise Missing()
        return list(zip(self.sel, w))


class Engine:
    def __init__(self, seed, linear=False):
        self.rng = Random(seed)
        self.linear = linear
        self.nodes, self.deg, self.fun, self.val, self.g, self.m = [], [], [], [], [], []
        self.cache = {}
        # stage 0: the origin, evaluation at 0, good of every order (degree 32 suffices here)
        self._append(Q(0), 32, ev(Q(0), 32), 33, [], [])

    def _append(self, x, k, f, v, g, m):
        assert len(f) == k + 1
        self.nodes.append(x); self.deg.append(k); self.fun.append(f); self.val.append(v)
        self.g.append(g); self.m.append(m)
        for key in list(self.cache):
            kk, vv = key
            ids, S = self.cache[key]
            if k >= kk and v >= vv and S.rank() < kk + 1:
                del self.cache[key]

    def space(self, k, v):
        key = (k, v)
        if key not in self.cache:
            ids = [i for i in range(len(self.fun)) if self.deg[i] >= k and self.val[i] >= v]
            self.cache[key] = (ids, Space([self.fun[i][:k + 1] for i in ids], k + 1))
        return self.cache[key]

    def fit(self, k, v, f):
        ids, S = self.space(k, v)
        return [(ids[i], w) for i, w in S.fit(f) if w != 0]

    def full(self, k, v):
        return self.space(k, v)[1].rank() == k + 1

    def node(self):
        while True:
            x = Q(self.rng.randint(1, 988), 997)
            if x not in self.nodes:
                return x

    def stage(self, x, k, f, vmin=0, previous=False):
        f = list(f)
        g = self.fit(k - 1, 0, Ji(f))
        t = mult(f, x)
        if previous:
            assert t == self.fun[-1][:k] and self.val[-1] >= vmin
            m = [(len(self.fun) - 1, Q(1))]
        else:
            m = self.fit(k - 1, vmin, t) if any(s != 0 for s in t) else []
        v = min([k + 1] + [self.val[i] for i, _ in m])
        if not self.linear:
            assert 2 * v >= k + 1
        self._append(x, k, f, v, g, m)

    def U(self, k, v):
        rows = [self.fun[i][:k + 1] for i in range(len(self.fun)) if self.deg[i] >= k and self.val[i] >= v]
        return nullbasis(rows, k + 1)

    def front(self):
        return next(k for k in range(35) if not self.full(k, 0)) - 1

    def marks(self, k):
        return [i for i, v in enumerate(self.val) if v >= k + 1]


# ---- the recipe steps (choices and order of random calls as in the claimed construction) ----

def distinct_nodes(s, w):
    xs = []
    while len(xs) < w:
        x = s.node()
        if x not in xs:
            xs.append(x)
    return xs


def suffix_products(xs):
    """p[i] = prod_{u >= i} (t - xs[u]), p[len(xs)] = 1."""
    p = [[Q(1)]]
    for x in reversed(xs):
        p.insert(0, pmul([-x, Q(1)], p[0]))
    return p


def layer(s, start, cap, w, vmin):
    xs = distinct_nodes(s, w)
    p = suffix_products(xs)
    o = [min(start + i, cap) for i in range(w)]
    width = max(k + w - i for i, k in enumerate(o))
    C = [pmul(u, p[0]) for u in s.U(start - 1, vmin)]
    for i, k in enumerate(o):
        C.extend(pmul(Jpoly(u), p[i + 1]) for u in s.U(k - 1, 0))
    C = [c + [Q(0)] * (width - len(c)) for c in C]
    N = nullbasis(C, width)
    if len(N) < 2:
        raise Missing(('layer', start, cap, w))
    weights = [Q(s.rng.randrange(1, 19)) for _ in N]
    psi = [dot(weights, [z[j] for z in N]) for j in range(width)]
    for i, (x, k) in enumerate(zip(xs, o)):
        f = [dot(p[i + 1], psi[j:]) for j in range(k + 1)]
        s.stage(x, k, f, vmin, i > 0)


def prepared(s, k, m, ys, vmin):
    """Stage with coefficient one on integral over [0, y_m], modulo lower integrals and evaluations."""
    x = s.node()
    T = [Ji(ev(y, k + 1)) for y in ys[:m]] + [ev(y, k) for y in ys[:m - 1]]
    tests = [Jpoly(u) for u in s.U(k - 1, 0)] + [pmul([-x, Q(1)], u) for u in s.U(k - 1, vmin)]
    C = [[dot(v, t) for t in T] for v in tests]
    N = nullbasis(C, len(T))
    if not N:
        raise Missing(('prep', m))
    coeff = [sum(((i + 1) * N[i][c] for i in range(len(N))), Q(0)) for c in range(len(T))]
    if coeff[m - 1] == 0:
        raise Missing(('prep', m))
    f = [dot(coeff, [t[j] for t in T]) / coeff[m - 1] for j in range(k + 1)]
    s.stage(x, k, f, vmin)


def finish(s, K, ngood, vmin):
    ys = distinct_nodes(s, ngood)
    for m in range(ngood, 0, -1):
        prepared(s, K, m, ys, vmin)
    for y in ys:
        s.stage(y, K + 1, ev(y, K + 1), vmin)
    while not s.full(K, vmin):
        x = s.node()
        f = [Q(s.rng.randrange(1, 97), 101) for _ in range(K + 1)]
        s.stage(x, K, f, vmin)


def extend(s, h, K, threshold, prev, stop):
    for n in range(h + 1, K + 12):
        nu = [Q(s.rng.randrange(1, 19))] + [(j + 1) * v for j, v in enumerate(prev)]
        f = next(k - 1 for k in range(K + 2) if not s.full(k, threshold))
        xs = distinct_nodes(s, n - min(f, K - 1))
        fs = [nu]
        for x in reversed(xs[1:]):
            fs.insert(0, mult(fs[0], x))
        for i, (x, fn) in enumerate(zip(xs, fs)):
            if stop():
                return
            k = min(f + 1 + i, K)
            s.stage(x, k, fn[:k + 1], threshold, i > 0)
        prev = nu


def terminal(marks, d, high):
    """eta(t^i) = d^{-i} * integral_0^1 pi(1-s) s^i ds, pi(t) = prod (t - mark)."""
    W = [Q(1)]                       # coefficients in s of prod (1 - x - s)
    for x in marks:
        W = pmul(W, [1 - x, Q(-1)])
    return [sum((W[j] / (i + j + 1) for j in range(len(W))), Q(0)) / d ** i for i in range(high + 1)]


def pipe_terminal(s, q, e, I, marks, d):
    hi = e + I
    fs = {hi: terminal(marks, d, hi)}
    for n in range(hi - 1, q, -1):
        fs[n] = Ji(fs[n + 1])
    front = q
    for n in range(q + 1, hi + 1):
        if n == hi:
            front = min(front, e - 1)
        xs = distinct_nodes(s, n - front)
        F = [fs[n]]
        for x in reversed(xs[1:]):
            F.insert(0, mult(F[0], x))
        for j, (x, f) in enumerate(zip(xs, F)):
            i = front + 1 + j
            o = min(i, e + (n == hi))
            s.stage(x, o, f[:o + 1], 0, j > 0)
        while front < e and s.full(front + 1, 0):
            front += 1
    return front == e
