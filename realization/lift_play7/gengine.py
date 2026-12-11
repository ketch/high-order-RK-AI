"""Field-generic exact engine for the distinct-node one-end game (../growth_measure/NOTES.md, Section 1).

Fields (all exact): Q (flint fmpq), F_q (flint nmod), Q(p) (rational functions in one variable, class RF),
and number fields Q[a]/(g) (class NFe).  Every field object F provides: zero, one, c(n, d=1), from_q(fmpq), iszero(a), s(a).

State: U_j (j = 0..k), subspaces of P_j, stored as RREF bases of coefficient vectors of length k+1 (index i = coefficient of t^i).
A functional nu on P_H is a vector of length k+1 with nu(t^i) = nu[i] (zero for i > H).
Move (node x, order H, nu): nu kills W_x(H) = J U_(H-1) + (t-x) U_(H-1) and not U_H; then U_j <- U_j cap ker nu (j <= H).
"""
from flint import fmpq, fmpq_poly, nmod


# ----------------------------------------------------------------------------------------------------------- fields
class QField:
    name = 'Q'
    zero, one = fmpq(0), fmpq(1)

    def c(self, n, d=1): return fmpq(n, d)
    def from_q(self, a): return fmpq(a)
    def iszero(self, a): return a == 0
    def s(self, a): return str(a)


class FqField:
    def __init__(self, q):
        self.q = q
        self.name = 'F_%d' % q
        self.zero, self.one = nmod(0, q), nmod(1, q)

    def c(self, n, d=1): return nmod(n, self.q) / nmod(d, self.q)
    def from_q(self, a):
        a = fmpq(a)
        return nmod(int(a.p), self.q) / nmod(int(a.q), self.q)
    def iszero(self, a): return a == 0
    def s(self, a): return str(int(a))


class RF:
    """element of Q(p): num/den, den monic, gcd 1."""
    __slots__ = ('n', 'd')

    def __init__(self, n, d=None):
        if d is None:
            d = fmpq_poly([1])
        if n.is_zero():
            self.n, self.d = n, fmpq_poly([1]); return
        g = n.gcd(d)
        if g.degree() > 0:
            n, d = _exq(n, g), _exq(d, g)
        lc = d.leading_coefficient()
        self.n, self.d = n / lc, d / lc

    def __add__(s, b): b = _rf(b); return RF(s.n * b.d + b.n * s.d, s.d * b.d)
    __radd__ = __add__
    def __sub__(s, b): b = _rf(b); return RF(s.n * b.d - b.n * s.d, s.d * b.d)
    def __rsub__(s, b): return _rf(b) - s
    def __mul__(s, b): b = _rf(b); return RF(s.n * b.n, s.d * b.d)
    __rmul__ = __mul__
    def __neg__(s): return RF(-s.n, s.d)
    def __truediv__(s, b):
        b = _rf(b)
        assert not b.n.is_zero(), 'division by zero in Q(p)'
        return RF(s.n * b.d, s.d * b.n)
    def __rtruediv__(s, b): return _rf(b) / s
    def __eq__(s, b): b = _rf(b); return (s.n * b.d - b.n * s.d).is_zero()
    def __hash__(s): return hash((str(s.n), str(s.d)))
    def __repr__(s): return '(%s)/(%s)' % (s.n, s.d)


def _exq(a, b):
    q, r = divmod(a, b)
    assert r.is_zero()
    return q


def _rf(b):
    if isinstance(b, RF):
        return b
    return RF(fmpq_poly([fmpq(b)]))


class RFField:
    name = 'Q(p)'

    def __init__(self):
        self.zero, self.one = RF(fmpq_poly([0])), RF(fmpq_poly([1]))
        self.p = RF(fmpq_poly([0, 1]))

    def c(self, n, d=1): return RF(fmpq_poly([fmpq(n, d)]))
    def from_q(self, a): return RF(fmpq_poly([fmpq(a)]))
    def iszero(self, a): return a.n.is_zero()
    def s(self, a): return repr(a)


class NFe:
    __slots__ = ('p', 'F')

    def __init__(self, p, F):
        self.F = F
        self.p = p % F.g if p.degree() >= F.g.degree() else p

    def _c(s, b): return b.p if isinstance(b, NFe) else fmpq_poly([fmpq(b)])
    def __add__(s, b): return NFe(s.p + s._c(b), s.F)
    __radd__ = __add__
    def __sub__(s, b): return NFe(s.p - s._c(b), s.F)
    def __rsub__(s, b): return NFe(s._c(b) - s.p, s.F)
    def __mul__(s, b): return NFe(s.p * s._c(b), s.F)
    __rmul__ = __mul__
    def __neg__(s): return NFe(-s.p, s.F)
    def inv(s):
        g, a, _ = s.p.xgcd(s.F.g)
        assert g.degree() == 0 and not g.is_zero(), 'division by zero in K'
        return NFe(a / g[0], s.F)
    def __truediv__(s, b):
        if not isinstance(b, NFe):
            b = NFe(fmpq_poly([fmpq(b)]), s.F)
        return s * b.inv()
    def __rtruediv__(s, b): return NFe(s._c(b), s.F) * s.inv()
    def __eq__(s, b): return (s.p - s._c(b)).is_zero()
    def __hash__(s): return hash(str(s.p))
    def __repr__(s): return 'K(%s)' % s.p


class NFField:
    """K = Q[a]/(g), g irreducible over Q (asserted)."""
    def __init__(self, g):
        g = fmpq_poly(g)
        c, fac = g.factor()
        assert len(fac) == 1 and fac[0][1] == 1, 'defining polynomial not irreducible'
        self.g = g / g.leading_coefficient()
        self.name = 'Q[a]/(%s)' % self.g
        self.zero, self.one = NFe(fmpq_poly([0]), self), NFe(fmpq_poly([1]), self)
        self.a = NFe(fmpq_poly([0, 1]), self)

    def c(self, n, d=1): return NFe(fmpq_poly([fmpq(n, d)]), self)
    def from_q(self, a): return NFe(fmpq_poly([fmpq(a)]), self)
    def iszero(self, a): return a.p.is_zero()
    def s(self, a): return str(a.p)


# -------------------------------------------------------------------------------------------------- linear algebra
def rref(F, rows, ncols):
    """RREF of a list of rows; returns (nonzero rows, pivot columns)."""
    R = [list(r) for r in rows]
    piv = []
    r = 0
    for c in range(ncols):
        sel = next((i for i in range(r, len(R)) if not F.iszero(R[i][c])), None)
        if sel is None:
            continue
        R[r], R[sel] = R[sel], R[r]
        iv = F.one / R[r][c]
        R[r] = [a * iv for a in R[r]]
        for i in range(len(R)):
            if i != r and not F.iszero(R[i][c]):
                f = R[i][c]
                R[i] = [a - f * b for a, b in zip(R[i], R[r])]
        piv.append(c)
        r += 1
        if r == len(R):
            break
    return R[:r], piv


def rank(F, rows, ncols):
    return len(rref(F, rows, ncols)[0]) if rows else 0


def nullspace(F, rows, ncols):
    """basis of {v : r . v = 0 for all rows r}."""
    if not rows:
        return [[F.one if i == j else F.zero for i in range(ncols)] for j in range(ncols)]
    R, piv = rref(F, rows, ncols)
    out = []
    for f in range(ncols):
        if f in piv:
            continue
        v = [F.zero] * ncols
        v[f] = F.one
        for i, pc in enumerate(piv):
            v[pc] = -R[i][f]
        out.append(v)
    return out


def det(F, M):
    n = len(M)
    A = [list(r) for r in M]
    d = F.one
    for c in range(n):
        sel = next((i for i in range(c, n) if not F.iszero(A[i][c])), None)
        if sel is None:
            return F.zero
        if sel != c:
            A[c], A[sel] = A[sel], A[c]
            d = -d
        d = d * A[c][c]
        iv = F.one / A[c][c]
        for i in range(c + 1, n):
            if not F.iszero(A[i][c]):
                f = A[i][c] * iv
                A[i] = [a - f * b for a, b in zip(A[i], A[c])]
    return d


def dot(F, a, b):
    s = F.zero
    for x, y in zip(a, b):
        s = s + x * y
    return s


def coords(F, B, w):
    """coordinates of w in the basis B (rows, RREF with pivots); asserts membership."""
    n = len(B)
    cols = len(w)
    # solve sum c_a B[a] = w : columns system
    rows = [[B[a][m] for a in range(n)] + [w[m]] for m in range(cols)]
    R, piv = rref(F, rows, n + 1)
    assert n not in piv, 'vector not in the span'
    assert len(piv) == n, 'basis not independent'
    c = [F.zero] * n
    for i, pc in enumerate(piv):
        c[pc] = R[i][n]
    return c


# ---------------------------------------------------------------------------------------------------------- state
class GState:
    def __init__(self, k, F):
        self.k, self.F = k, F
        self.U = [[[F.one if i == l else F.zero for i in range(k + 1)] for l in range(j + 1)] for j in range(k + 1)]
        self.inv = [F.zero] + [F.c(1, i) for i in range(1, k + 2)]
        self.used, self.orders, self.moves, self.cuts = [], [], [], []

    def copy(self):
        s = GState.__new__(GState)
        s.k, s.F, s.inv = self.k, self.F, self.inv
        s.U = [[list(r) for r in B] for B in self.U]
        s.used, s.orders, s.moves, s.cuts = list(self.used), list(self.orders), list(self.moves), list(self.cuts)
        return s

    def u(self):
        return [len(B) for B in self.U]

    def J(self, v):
        assert self.F.iszero(v[self.k])
        return [self.F.zero] + [v[i] * self.inv[i + 1] for i in range(self.k)]

    def tm(self, v, x):
        assert self.F.iszero(v[self.k])
        return [(v[i - 1] if i else self.F.zero) - x * v[i] for i in range(self.k + 1)]

    def Dl(self, h, y):
        """h + (t - y) h'"""
        F, k = self.F, self.k
        d = [h[i + 1] * F.c(i + 1) for i in range(k)] + [F.zero]
        return [a + b for a, b in zip(h, self.tm(d, y))]

    def W(self, H, x):
        return [self.J(u) for u in self.U[H - 1]] + [self.tm(u, x) for u in self.U[H - 1]] if H >= 1 else []

    def rank(self, rows):
        return rank(self.F, rows, self.k + 1)

    def ann(self, rows, H):
        """basis of functionals on P_H (padded to length k+1) killing all rows."""
        F, k = self.F, self.k
        N = nullspace(F, [r[:H + 1] for r in rows], H + 1)
        return [v + [F.zero] * (k - H) for v in N]

    def slack(self, j, x):
        return len(self.U[j]) - self.rank(self.W(j, x))

    def isused(self, x):
        return any(self.F.iszero(x - y) for y in self.used)

    def apply(self, x, H, nu, check=True):
        F = self.F
        assert not self.isused(x), 'repeated node'
        assert all(F.iszero(c) for c in nu[H + 1:]), 'functional not supported on P_H'
        assert all(F.iszero(dot(F, w, nu)) for w in self.W(H, x)), 'nu does not kill W_x(H)'
        assert any(not F.iszero(dot(F, r, nu)) for r in self.U[H]), 'nu does not cut U_H'
        L = None
        for j in range(H + 1):
            B = self.U[j]
            vals = [dot(F, r, nu) for r in B]
            idx = next((i for i, v in enumerate(vals) if not F.iszero(v)), None)
            if idx is None:
                assert L is None, 'levels cut do not form an interval'
                continue
            L = j if L is None else L
            nb = [[ra - (vals[a] / vals[idx]) * ri for ra, ri in zip(B[a], B[idx])] for a in range(len(B)) if a != idx]
            R, _ = rref(F, nb, self.k + 1) if nb else ([], [])
            assert len(R) == len(B) - 1
            self.U[j] = R
        self.used.append(x); self.orders.append(H); self.moves.append((x, H, nu)); self.cuts.append((L, H))
        if check:
            self.check_closure()
        return L

    def check_closure(self):
        """U_(j-1) + t U_(j-1) + J U_(j-1) inside U_j (fail fast)."""
        for j in range(1, self.k + 1):
            if not self.U[j - 1]:
                continue
            r0 = self.rank(self.U[j])
            assert r0 == len(self.U[j])
            ext = self.U[j] + self.U[j - 1] + self.W(j, self.F.zero)
            assert self.rank(ext) == r0, 'closure violated'

    def T(self, j, y):
        """basis of T_y(U_j) = {h in U_j : h(0) = 0, h + (t - y) h' in U_j}."""
        F = self.F
        B = self.U[j]
        if not B:
            return []
        Phi = self.ann(B, j)
        img = [self.Dl(b, y) for b in B]
        rows = [[b[0] for b in B]] + [[dot(F, ph, im) for im in img] for ph in Phi]
        N = nullspace(F, rows, len(B))
        return [[dot(F, c, [B[a][m] for a in range(len(B))]) for m in range(self.k + 1)] for c in N]

    def d(self):
        return [sum(1 for o in self.orders if o < j) for j in range(self.k + 1)]


def embed(S, G, conv):
    """copy the play of state S into a new state over the field G, converting scalars with conv; every move re-checked."""
    T = GState(S.k, G)
    for (x, H, nu) in S.moves:
        T.apply(conv(x), H, [conv(c) for c in nu], check=False)
    T.check_closure()
    return T
