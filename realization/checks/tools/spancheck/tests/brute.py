"""Brute-force reference for the tests: enumerate all rooted trees through order p, evaluate every condition
b.u(t) = 1/gamma(t) exactly, and compute the rank of the joint vectors J(t) = (u(t), (|t|/gamma(t)) e_(|t|-1)) of
each grade. Independent of spancheck.py and rings.py: its own tree generator and its own field arithmetic
(Q with Fraction; Q(theta) = Q[x]/(m) with Fraction coefficient vectors, products reduced by long division,
inverses by solving the d x d multiplication system).
"""
from fractions import Fraction


# ---------------------------------------------------------------------------------------------------- trees

def all_trees(pmax):
    """dict n -> list of trees with n vertices; a tree is a sorted tuple of its root's subtrees (leaf = ())"""
    T = {1: [()]}
    for n in range(2, pmax + 1):
        out = set()
        # multisets of subtrees with sizes summing to n-1: choose in nonincreasing order of (size, index)
        flat = [(sz, k) for sz in range(1, n) for k in range(len(T[sz]))]

        def gen(rem, start, acc):
            if rem == 0:
                out.add(tuple(sorted(T[sz][k] for sz, k in acc)))
                return
            for idx in range(start, len(flat)):
                sz, k = flat[idx]
                if sz <= rem:
                    gen(rem - sz, idx, acc + [(sz, k)])
        gen(n - 1, 0, [])
        T[n] = sorted(out)
    return T


def size(t):
    return 1 + sum(size(c) for c in t)


def gamma(t):
    g = size(t)
    for c in t:
        g *= gamma(c)
    return g


# ---------------------------------------------------------------------------------------------------- fields

class QField:
    d = 1

    def __init__(self):
        self.zero, self.one = Fraction(0), Fraction(1)

    def c(self, co):  # coefficient list -> element
        return Fraction(co[0]) if co else Fraction(0)

    def add(self, a, b): return a + b
    def sub(self, a, b): return a - b
    def mul(self, a, b): return a * b
    def iszero(self, a): return a == 0
    def inv(self, a): return 1 / a
    def rat(self, q): return Fraction(q)


class NField:
    """Q[x]/(m), m irreducible (inverses fail otherwise); elements: tuples of d Fractions"""

    def __init__(self, m):
        m = [Fraction(x) for x in m]
        while m[-1] == 0:
            m.pop()
        m = [x / m[-1] for x in m]
        self.m, self.d = m, len(m) - 1
        self.zero = tuple([Fraction(0)] * self.d)
        self.one = tuple([Fraction(1)] + [Fraction(0)] * (self.d - 1))

    def red(self, a):
        a = list(a)
        d, m = self.d, self.m
        for k in range(len(a) - 1, d - 1, -1):
            c = a[k]
            if c:
                for i in range(d + 1):
                    a[k - d + i] -= c * m[i]
        a = a[:d] + [Fraction(0)] * max(0, d - len(a))
        return tuple(a)

    def c(self, co):
        return self.red([Fraction(x) for x in co]) if co else self.zero

    def add(self, a, b): return tuple(x + y for x, y in zip(a, b))
    def sub(self, a, b): return tuple(x - y for x, y in zip(a, b))

    def mul(self, a, b):
        r = [Fraction(0)] * (2 * self.d - 1)
        for i, x in enumerate(a):
            if x:
                for j, y in enumerate(b):
                    if y:
                        r[i + j] += x * y
        return self.red(r)

    def iszero(self, a): return not any(a)
    def rat(self, q): return self.c([Fraction(q)])

    def inv(self, a):
        # columns: a * x^k; solve M y = e_0
        d = self.d
        cols, xk = [], self.one
        X = self.c([0, 1]) if d > 1 else None
        for k in range(d):
            cols.append(self.mul(a, xk))
            if d > 1:
                xk = self.mul(xk, X)
        M = [[cols[k][i] for k in range(d)] + [Fraction(1 if i == 0 else 0)] for i in range(d)]
        for col in range(d):
            piv = next(r for r in range(col, d) if M[r][col] != 0)  # StopIteration if singular
            M[col], M[piv] = M[piv], M[col]
            f = M[col][col]
            M[col] = [x / f for x in M[col]]
            for r in range(d):
                if r != col and M[r][col] != 0:
                    g = M[r][col]
                    M[r] = [x - g * y for x, y in zip(M[r], M[col])]
        return tuple(M[i][d] for i in range(d))


class TowerField:
    """Q[y1..yn]/(m1, ..., mn), each m_i monic in y_i over the previous level (a leading coefficient that is a
    nonzero rational is divided out). Elements: nested lists (level-1 element: list of d1 Fractions; level-i element:
    list of d_i level-(i-1) elements). Products by nested polynomial multiplication and reduction. No inverses
    (brute force without the span dimensions)."""

    def __init__(self, rels):
        self.n = len(rels)
        self.degs, self.mods = [], []
        for lvl, (name, rel) in enumerate(rels):
            dn = max(e[lvl] for e in rel)
            lead = {e: c for e, c in rel.items() if e[lvl] == dn}
            assert len(lead) == 1 and list(lead)[0][:lvl] == (0,) * lvl, 'leading coefficient must be a number'
            lc = list(lead.values())[0]
            self.degs.append(dn)
            mod = []
            for k in range(dn + 1):
                pd = {e[:lvl]: c / lc for e, c in rel.items() if e[lvl] == k}
                mod.append(self._conv(pd, lvl))  # element of level lvl-1 (or a Fraction for lvl = 0)
            self.mods.append(mod)
        self.zero = self._zero(self.n)
        self.one = self._const(Fraction(1), self.n)
        self._cache = {}

    def _zero(self, lvl):
        if lvl == 0:
            return Fraction(0)
        return [self._zero(lvl - 1) for _ in range(self.degs[lvl - 1])]

    def _const(self, q, lvl):
        if lvl == 0:
            return Fraction(q)
        z = self._zero(lvl)
        z[0] = self._const(q, lvl - 1)
        return z

    def _add(self, a, b, lvl):
        if lvl == 0:
            return a + b
        return [self._add(x, y, lvl - 1) for x, y in zip(a, b)]

    def _neg(self, a, lvl):
        if lvl == 0:
            return -a
        return [self._neg(x, lvl - 1) for x in a]

    def _iszero(self, a, lvl):
        if lvl == 0:
            return a == 0
        return all(self._iszero(x, lvl - 1) for x in a)

    def _mul(self, a, b, lvl):
        if lvl == 0:
            return a * b
        d, mod = self.degs[lvl - 1], self.mods[lvl - 1]
        pr = [self._zero(lvl - 1) for _ in range(2 * d - 1)]
        for i, x in enumerate(a):
            if self._iszero(x, lvl - 1):
                continue
            for j, y in enumerate(b):
                if self._iszero(y, lvl - 1):
                    continue
                pr[i + j] = self._add(pr[i + j], self._mul(x, y, lvl - 1), lvl - 1)
        for t in range(2 * d - 2, d - 1, -1):
            c = pr[t]
            if self._iszero(c, lvl - 1):
                continue
            pr[t] = self._zero(lvl - 1)
            for r in range(d):
                pr[t - d + r] = self._add(pr[t - d + r], self._neg(self._mul(c, mod[r], lvl - 1), lvl - 1), lvl - 1)
        return pr[:d]

    def _gen(self, k, lvl):
        """variable k (0-based, k < lvl) as an element of level lvl"""
        if k == lvl - 1:
            if self.degs[k] >= 2:
                z = self._zero(lvl)
                z[1] = self._const(Fraction(1), lvl - 1)
                return z
            z = self._zero(lvl)  # degree 1: y = -m0
            z[0] = self._neg(self.mods[k][0], lvl - 1)
            return z
        z = self._zero(lvl)
        z[0] = self._gen(k, lvl - 1)
        return z

    def _conv(self, pd, lvl):
        """polynomial dict in variables 0..lvl-1 -> element of level lvl"""
        acc = self._zero(lvl)
        for e, c in pd.items():
            t = self._const(c, lvl)
            for k, ek in enumerate(e):
                for _ in range(ek):
                    t = self._mul(t, self._gen(k, lvl), lvl)
            acc = self._add(acc, t, lvl)
        return acc

    def c(self, pd):
        return self._conv(pd, self.n) if pd else self.zero

    def add(self, a, b): return self._add(a, b, self.n)
    def sub(self, a, b): return self._add(a, self._neg(b, self.n), self.n)
    def mul(self, a, b): return self._mul(a, b, self.n)
    def iszero(self, a): return self._iszero(a, self.n)
    def rat(self, q): return self._const(Fraction(q), self.n)


# ---------------------------------------------------------------------------------------------------- brute force

def brute(A, b, p, F, want_dims=True, stop_at_failure=False):
    """A, b: entries as coefficient lists (or rationals for QField). Returns (first failing order or None,
    list of trees failing at that order, joint-span dimension through each grade 0..p-1 (or None))."""
    s = len(b)
    Ae = [[F.c(A[i][j]) for j in range(s)] for i in range(s)]
    be = [F.c(x) for x in b]
    T = all_trees(p)
    memo_u, memo_Au = {}, {}

    def Au(t):
        if t not in memo_Au:
            v = u(t)
            memo_Au[t] = [_dot(F, Ae[i], v) for i in range(s)]
        return memo_Au[t]

    def u(t):
        if t not in memo_u:
            v = [F.one] * s
            for c in t:
                w = Au(c)
                v = [F.mul(x, y) for x, y in zip(v, w)]
            memo_u[t] = v
        return memo_u[t]

    first, failing = None, []
    dims = [] if want_dims else None
    rows = []  # echelon rows for the running rank
    for n in range(1, p + 1):
        for t in T[n]:
            v = u(t)
            val = F.sub(_dot(F, be, v), F.rat(Fraction(1, gamma(t))))
            if not F.iszero(val):
                if first is None:
                    first = n
                if first == n:
                    failing.append(t)
            if want_dims:
                poly = [F.zero] * p
                poly[n - 1] = F.rat(Fraction(n, gamma(t)))
                _insert(F, rows, v + poly)
        if want_dims:
            dims.append(len(rows))
        if stop_at_failure and first is not None:
            break
    return first, failing, dims


def _dot(F, a, v):
    acc = F.zero
    for x, y in zip(a, v):
        if not F.iszero(x) and not F.iszero(y):
            acc = F.add(acc, F.mul(x, y))
    return acc


def _insert(F, rows, vec):
    """rows: list of (pivot, row normalized to 1 at pivot), echelon; add vec if independent"""
    v = list(vec)
    for piv, r in rows:
        f = v[piv]
        if not F.iszero(f):
            v = [F.sub(x, F.mul(f, y)) for x, y in zip(v, r)]
    piv = next((k for k, x in enumerate(v) if not F.iszero(x)), None)
    if piv is None:
        return False
    f = F.inv(v[piv])
    v = [F.mul(x, f) for x in v]
    rows.append((piv, v))
    rows.sort(key=lambda pr: pr[0])
    return True


def tree_value(A, b, t, F):
    """b.u(t) - 1/gamma(t) for one tree"""
    s = len(b)
    Ae = [[F.c(A[i][j]) for j in range(s)] for i in range(s)]
    be = [F.c(x) for x in b]

    def u(t):
        v = [F.one] * s
        for c in t:
            w = u(c)
            w = [_dot(F, Ae[i], w) for i in range(s)]
            v = [F.mul(x, y) for x, y in zip(v, w)]
        return v
    return F.sub(_dot(F, be, u(t)), F.rat(Fraction(1, gamma(t))))


if __name__ == '__main__':
    T = all_trees(10)
    print([len(T[n]) for n in sorted(T)])  # 1 1 2 4 9 20 48 115 286 719
