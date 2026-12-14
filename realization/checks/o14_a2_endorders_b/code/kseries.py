"""Exact truncated power series over a number field K = Q[a]/(m(a)), with absolute-precision tracking.

A series is stored as d fmpq_poly's (coefficient of a^i, i < d) in the variable T, together with an absolute
precision N: every coefficient of T^j with j < N is exact; nothing is known beyond. N = INF for exact
polynomials.  Precision rules (standard, valuation-based):
  add:  N = min(N1, N2)
  mul:  N = min(N1 + v2, N2 + v1), v = known valuation (v = N if the series is zero to its precision)
  shift by T^-v: allowed only if the series is known to be divisible by T^v; N -= v
  inverse of a unit (v = 0): N unchanged.
Orders read from a series are exact if the series is nonzero to its precision; otherwise only ord >= N.
"""
import flint

INF = 10**9
Q = flint.fmpq
QP = flint.fmpq_poly


class Field:
    def __init__(self, minpoly):
        """minpoly: fmpq_poly, irreducible over Q (degree 1 allowed: K = Q)."""
        self.m = QP(minpoly)
        assert self.m.degree() >= 1
        self.m = self.m / self.m.coeffs()[-1]  # monic
        self.d = self.m.degree()
        d = self.d
        # reductions of a^s for s < 2d - 1
        self.red = []
        for s in range(2 * d - 1):
            r = QP([0] * s + [1]) % self.m
            c = [Q(x) for x in r.coeffs()] + [Q(0)] * d
            self.red.append(c[:d])

    def elem(self, poly):
        """element given as fmpq_poly (in a) -> reduced coefficient list."""
        r = QP(poly) % self.m
        c = [Q(x) for x in r.coeffs()] + [Q(0)] * self.d
        return c[:self.d]

    def inv_elem(self, c):
        p = QP(c)
        assert not p.is_zero()
        g, s, t = p.xgcd(self.m)
        assert g.degree() == 0
        return self.elem(s / g.coeffs()[0])

    def mul_elem(self, x, y):
        return self.elem(QP(x) * QP(y))

    def is_zero_elem(self, c):
        return all(x == 0 for x in c)


def trunc(p, N):
    if N >= INF:
        return p
    return p.truncate(N) if p.length() > N else p


def pval(p):
    """valuation of fmpq_poly (INF if zero); scans from the constant term."""
    if p.is_zero():
        return INF
    j = 0
    while p[j] == 0:
        j += 1
    return j


class S:
    __slots__ = ('K', 'c', 'N', '_v')

    def __init__(self, K, comps, N=INF):
        self.K = K
        self.N = N
        self.c = [trunc(QP(x), N) for x in comps]
        self._v = None

    @staticmethod
    def const(K, elem, N=INF):
        return S(K, [QP([x]) for x in elem], N)

    @staticmethod
    def zero(K, N=INF):
        return S(K, [QP(0)] * K.d, N)

    @staticmethod
    def from_qpoly(K, p, N=INF):
        """rational series p in T (fmpq_poly) as element of K[[T]]."""
        return S(K, [QP(p)] + [QP(0)] * (K.d - 1), N)

    def val(self):
        if self._v is None:
            self._v = min(min(pval(x) for x in self.c), self.N)
        return self._v

    def is_zero(self):
        return self.val() >= self.N

    def coeff(self, j):
        assert j < self.N
        out = []
        for x in self.c:
            cs = x.coeffs()
            out.append(Q(cs[j]) if j < len(cs) else Q(0))
        return out

    def __add__(self, o):
        N = min(self.N, o.N)
        return S(self.K, [trunc(a + b, N) for a, b in zip(self.c, o.c)], N)

    def __sub__(self, o):
        N = min(self.N, o.N)
        return S(self.K, [trunc(a - b, N) for a, b in zip(self.c, o.c)], N)

    def __neg__(self):
        return S(self.K, [-a for a in self.c], self.N)

    def scale(self, elem):
        """multiply by a field element (list of d rationals); precision unchanged."""
        return self * S.const(self.K, elem)

    def scalar(self, q):
        return S(self.K, [a * Q(q) for a in self.c], self.N)

    def __mul__(self, o):
        K = self.K
        v1, v2 = self.val(), o.val()
        N = min(self.N + v2, o.N + v1, INF)
        d = K.d
        prods = [QP(0)] * (2 * d - 1)
        for i in range(d):
            if self.c[i].is_zero():
                continue
            for k in range(d):
                if o.c[k].is_zero():
                    continue
                pr = self.c[i].mul_low(o.c[k], N) if N < INF else self.c[i] * o.c[k]
                prods[i + k] = prods[i + k] + pr
        out = [QP(0)] * d
        for s in range(2 * d - 1):
            if prods[s].is_zero():
                continue
            if s < d:
                out[s] = out[s] + prods[s]
            else:
                for l in range(d):
                    r = K.red[s][l]
                    if r != 0:
                        out[l] = out[l] + prods[s] * r
        return S(K, out, N)

    def shift(self, v):
        """multiply by T^v (v >= 0) or divide by T^(-v) (requires known divisibility)."""
        if v >= 0:
            return S(self.K, [QP([0] * v + [Q(x) for x in a.coeffs()]) if not a.is_zero() else QP(0) for a in self.c],
                     self.N + v if self.N < INF else INF)
        v = -v
        assert self.val() >= v, 'shift: not divisible'
        return S(self.K, [QP([Q(x) for x in a.coeffs()][v:]) if a.length() > v else QP(0) for a in self.c],
                 self.N - v if self.N < INF else INF)

    def inv(self, N=None):
        """inverse of a unit series, to precision min(self.N, N)."""
        assert self.val() == 0, 'inv: not a unit'
        K = self.K
        Nt = self.N if N is None else min(self.N, N)
        assert Nt < INF
        x = S.const(K, K.inv_elem(self.coeff(0)), 1)
        prec = 1
        two = S.const(K, [Q(2)] + [Q(0)] * (K.d - 1))
        while prec < Nt:
            prec = min(2 * prec, Nt)
            a = self.trunc(prec)
            x = S(K, x.c, prec)
            x = x * (two - a * x)
            x = x.trunc(prec)
        return x

    def trunc(self, N):
        N = min(N, self.N)
        return S(self.K, self.c, N)

    def subs_pow(self, q):
        """T -> T^q."""
        out = []
        for a in self.c:
            cs = a.coeffs()
            nc = [Q(0)] * (q * (len(cs) - 1) + 1) if cs else [Q(0)]
            for j, x in enumerate(cs):
                nc[q * j] = Q(x)
            out.append(QP(nc))
        return S(self.K, out, q * self.N if self.N < INF else INF)

    def __repr__(self):
        return f'S(val={self.val()}, N={self.N})'


def ser_div(a, b):
    """a / b for b = T^v * unit, a known divisible by T^v; returns (a/T^v) * (b/T^v)^-1."""
    v = b.val()
    assert v < b.N, 'ser_div: divisor zero to precision'
    bu = b.shift(-v)
    au = a.shift(-v)
    N = min(au.N, bu.N)
    return (au * bu.inv(N)).trunc(N)


def det_valuation(mat):
    """Determinant of a square matrix of S by full-pivot elimination with least-valuation pivots.
    Returns (det_series_or_None, lower_bound, exact_flag):
      exact_flag True: every pivot resolved; det series returned (precision tracked), its order is exact
                       if nonzero to precision.
      exact_flag False: remaining r x r block zero to its precision; lower_bound = sum of pivot valuations +
                        sum over the remaining rows of the minimum precision in that row (a valid lower bound).
    """
    n = len(mat)
    A = [row[:] for row in mat]
    rows = list(range(n))
    cols = list(range(n))
    sign = 1
    pivots = []
    for step in range(n):
        # val() is the exact valuation of a resolved entry and the precision N of an entry that is zero to
        # its precision; in both cases a valid lower bound for the true valuation.
        best = None
        for i in rows:
            for j in cols:
                e = A[i][j]
                v = e.val()
                resolved = v < e.N
                key = (v, 0 if resolved else 1)
                if best is None or key < best[0]:
                    best = (key, i, j)
        (v, unres), pi, pj = best
        if unres:
            # the least lower bound sits on an unresolved entry: stop.  det(rest) >= sum over rows of the
            # least lower bound in the row (every permutation term), plus the pivot valuations.
            lb = sum(p.val() for p in pivots)
            lb += sum(min(A[i][j].val() for j in cols) for i in rows)
            return None, lb, False
        p = A[pi][pj]
        pivots.append(p)
        # sign bookkeeping: position of pivot in current ordering
        sign *= (-1) ** (rows.index(pi) + cols.index(pj))
        rows.remove(pi)
        cols.remove(pj)
        for i in rows:
            if A[i][pj].is_zero() and A[i][pj].N >= INF:
                continue
            m = ser_div(A[i][pj], p)
            for j in cols:
                A[i][j] = A[i][j] - m * A[pi][j]
    det = pivots[0]
    for p in pivots[1:]:
        det = det * p
    if sign < 0:
        det = -det
    return det, sum(p.val() for p in pivots), True
