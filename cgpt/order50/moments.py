"""Rational moment functionals, their predecessors, and the two stage constructions."""
import json
from random import Random

from flint import fmpq as Q, fmpq_mat as Mat, ctx

ctx.threads = 1


class Missing(Exception):
    pass


def dot(x, y):
    return sum((a * b for a, b in zip(x, y)))


def Ji(f):
    return [v / (i + 1) for i, v in enumerate(f[1:])]


def mult(f, x):
    return [b - x * a for a, b in zip(f, f[1:])]


def ev(x, k):
    return [x ** i for i in range(k + 1)]


def pad(f, k):
    return f + [Q(0)] * (k - len(f))


def piv(M):
    R, n = M.rref()
    return [next((j for j in range(R.ncols()) if R[i, j])) for i in range(n)]


class Space:
    """An ordered independent subset of the available moment rows."""

    def __init__(self, rows):
        self.ids = []
        self.cols = []
        if not rows:
            return
        self.ids = piv(Mat(rows).transpose())
        M = Mat([rows[i] for i in self.ids])
        self.cols = piv(M)
        self.M = M
        self.inv = None

    def fit(self, f):
        if not self.ids:
            if any(f):
                raise Missing()
            return []
        if self.inv is None:
            self.inv = Mat([[self.M[i, j] for j in self.cols] for i in range(self.M.nrows())]).inv()
        w = Mat([[f[j] for j in self.cols]]) * self.inv
        if self.M.nrows() != len(f) and (w * self.M).tolist()[0] != f:
            raise Missing()
        return list(zip(self.ids, w.tolist()[0]))


class Engine:
    """Store each signed row with its polynomial degree and support valuation."""

    def __init__(self, seed, linear=False):
        self.rows = []
        self.nodes = []
        self.moves = []
        self.cache = {}
        self.rng = Random(seed)
        self.linear = linear
        self.v = []
        self.append(Q(0), 32, ev(Q(0), 32), 33, None, None)

    def append(self, x, k, f, v, g, m):
        self.nodes.append(x)
        self.v.append(v)
        self.rows.append((k, f, v))
        self.moves.append((g, m))
        for key in list(self.cache):
            deg, threshold = key
            if deg <= k and v >= threshold and (len(self.cache[key][1].ids) < deg + 1):
                del self.cache[key]

    def space(self, k, v):
        key = (k, v)
        if key not in self.cache:
            ids = [i for i, (d, f, t) in enumerate(self.rows) if d >= k and t >= v]
            S = Space([f[:k + 1] for d, f, t in (self.rows[i] for i in ids)])
            self.cache[key] = (ids, S)
        return self.cache[key]

    def fit(self, k, v, f):
        ids, S = self.space(k, v)
        return [(ids[i], w) for i, w in S.fit(f) if w]

    def full(self, k, v):
        return len(self.space(k, v)[1].ids) == k + 1

    def node(self):
        while True:
            x = Q(self.rng.randint(1, 988), 997)
            if x not in self.nodes:
                return x

    def stage(self, x, k, f, vmin=0, previous=False):
        g = self.fit(k - 1, 0, Ji(f))
        t = mult(f, x)
        if previous:
            assert t == self.rows[-1][1][:k] and self.v[-1] >= vmin
            m = [(len(self.rows) - 1, Q(1))]
        else:
            m = self.fit(k - 1, vmin, t) if any(t) else []
        v = min([k + 1] + [self.v[i] for i, w in m])
        assert self.linear or 2 * v >= k + 1
        self.append(x, k, f, v, g, m)


def marks(s, k):
    return [i for i, v in enumerate(s.v) if v >= k + 1]


def terminal(ms, d, high):
    W = [Q(1)]
    for x in ms:
        v = [a * (1 - x) for a in W] + [Q(0)]
        for j, b in enumerate(W):
            v[j + 1] -= b
        W = v
    return [sum((t / (i + j + 1) for j, t in enumerate(W))) / d ** i for i in range(high + 1)]


def pipe_terminal(s, q, e, I, ms):
    """Prescribe the moments at the end and propagate integration backwards."""
    hi = e + I
    fs = {hi: terminal(ms, Q(23, 25), hi)}
    for n in range(hi - 1, q, -1):
        fs[n] = Ji(fs[n + 1])
    front = q
    for n in range(q + 1, hi + 1):
        if n == hi:
            front = min(front, e - 1)
        xs = []
        while len(xs) < n - front:
            x = s.node()
            if x not in xs:
                xs.append(x)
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


def zeros(rows, k):
    if not rows:
        return [[Q(int(i == j)) for i in range(k)] for j in range(k)]
    A, r = Mat(rows).rref()
    cols = [next((j for j in range(k) if A[i, j])) for i in range(r)]
    ans = []
    for j in range(k):
        if j in cols:
            continue
        x = [Q(int(i == j)) for i in range(k)]
        for a, c in enumerate(cols):
            x[c] = -A[a, j]
        ans.append(x)
    return ans


def U(s, k, v):
    return zeros([f[:k + 1] for d, f, t in s.rows if d >= k and t >= v], k + 1)


def pmul(a, b):
    r = [Q(0)] * (len(a) + len(b) - 1)
    for i, t in enumerate(a):
        for j, y in enumerate(b):
            r[i + j] += t * y
    return r


def J(u):
    return [Q(0)] + [v / (j + 1) for j, v in enumerate(u)]


def layer(s, start, cap, w, vmin):
    """Choose a common functional on all suffix products of this layer."""
    xs = []
    while len(xs) < w:
        x = s.node()
        if x not in xs:
            xs.append(x)
    p = [[Q(1)]]
    for x in xs[::-1]:
        p.insert(0, pmul([-x, 1], p[0]))
    o = [min(start + i, cap) for i in range(w)]
    width = max((k + w - i for i, k in enumerate(o)))
    C = [pmul(u, p[0]) for u in U(s, start - 1, vmin)]
    for i, k in enumerate(o):
        C.extend((pmul(J(u), p[i + 1]) for u in U(s, k - 1, 0)))
    N = zeros([pad(v, width) for v in C], width)
    if len(N) < 2:
        raise Missing(('no terminal', start, cap, w))
    weights = [Q(s.rng.randrange(1, 19)) for b in N]
    psi = [dot(weights, z) for z in zip(*N)]
    for i, (x, k) in enumerate(zip(xs, o)):
        f = [dot(p[i + 1], psi[j:]) for j in range(k + 1)]
        s.stage(x, k, f, vmin, i > 0)


def fixed(s, k, m, ys, vmin):
    """Prepare I_m modulo the lower numbered integrals and evaluations."""
    x = s.node()
    E = [ev(y, k) for y in ys[:m - 1]]
    ints = [Ji(ev(y, k + 1)) for y in ys[:m]]
    T = ints + E
    tests = [J(u) for u in U(s, k - 1, 0)]
    tests += [pmul([-x, 1], u) for u in U(s, k - 1, vmin)]
    C = [[dot(v, t) for t in T] for v in tests]
    N = zeros(C, len(T))
    coeff = [sum(((i + 1) * t for i, t in enumerate(col))) for col in zip(*N)]
    if len(coeff) < m or not coeff[m - 1]:
        raise Missing(('prep', m))
    f = [dot(coeff, col) / coeff[m - 1] for col in zip(*T)]
    s.stage(x, k, f, vmin)


def front(s):
    return next((k for k in range(35) if not s.full(k, 0))) - 1


def initial(s, filename, linear=False):
    data = json.loads(filename.read_text())
    if linear:
        stages = [(o, x, f, 0) for x, o, f, ch in data]
    else:
        stages = data['stages']
    for o, x, f, v in stages[1:]:
        s.stage(Q(x), o, list(map(Q, f)), v)


def finish(s, K, ngood, vmin):
    ys = []
    while len(ys) < ngood:
        x = s.node()
        if x not in ys:
            ys.append(x)
    for m in range(ngood, 0, -1):
        fixed(s, K, m, ys, vmin)
    for y in ys:
        s.stage(y, K + 1, ev(y, K + 1), vmin)
    while not s.full(K, vmin):
        s.stage(s.node(), K, [Q(s.rng.randrange(1, 97), 101) for _ in range(K + 1)], vmin)


def extend(s, h, K, threshold, prev, stop):
    """Extend successive terminal functionals by inverting composition with J."""
    for n in range(h + 1, K + 12):
        nu = [Q(s.rng.randrange(1, 19))] + [(j + 1) * v for j, v in enumerate(prev)]
        f = next((k - 1 for k in range(K + 2) if not s.full(k, threshold)))
        xs = []
        while len(xs) < n - min(f, K - 1):
            x = s.node()
            if x not in xs:
                xs.append(x)
        fs = [nu]
        for x in reversed(xs[1:]):
            fs.insert(0, mult(fs[0], x))
        for i, (x, fn) in enumerate(zip(xs, fs)):
            if stop():
                return
            k = min(f + 1 + i, K)
            s.stage(x, k, fn[:k + 1], threshold, i > 0)
        prev = nu
