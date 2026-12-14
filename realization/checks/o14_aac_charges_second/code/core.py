"""Exact arithmetic and the A2 objects of sec5_aa_curves.tex (order-14 note), written from the note's definitions.

Notation (note, Section 5 / Section 2):
  pair(p, q) = int_0^1 p(t) q(1-t) dt,  pair(t^i, t^j) = i! j! / (i+j+1)!
  J = integration from 0;  f = sum_{i=1}^5 f_i t^i (left quintic), g = sum g_j t^j (right quintic, own local time)
  lam = lambda_0 (central node, left time).
  Eight central equations (eq:aac-eight): pair(p, g) = 0 for
      p in {(t-lam)f, (t-lam)tf, (t-lam)Jf, (t-lam)t^2 f, (t-lam)tJf, J^2 f, tJ^2 f, J^3 f}.
  S^L_j = pair(t^j, (t-(1-lam)) g), j = 1..7 (eq:aac-SLR).
  Q(f;S): beta_i = f_{i+1} (i=0..4), m_i = S_{i+3}/((i+2)(i+3)) (i=0..4),
      b = -sum_{i=0}^3 beta_i m_{i+1},  d = -beta_4 sum_{i=0}^2 beta_i m_{i+2} - beta_3 b,
      Q = det [[m0,m1,m2,beta4 m3],[m1,m2,m3,beta4 m4],[m2,m3,m4,b],[beta4 m3,beta4 m4,b,d]].
  Q_L = Q(f; S^L).

All arithmetic is generic: coefficients may be Fractions, number-field elements (NFElem), or truncated power
series over them (PS). No floating point is used anywhere in this module.
"""
from fractions import Fraction as Fr
from math import factorial


# ---------------------------------------------------------------- number fields Q[x]/(m), m irreducible
class NF:
    def __init__(self, m, name="x"):
        m = [Fr(c) for c in m]                     # low -> high
        lead = m[-1]
        self.m = [c / lead for c in m]             # monic
        self.d = len(m) - 1
        self.name = name

    def __call__(self, c):
        if isinstance(c, NFElem):
            return c
        return NFElem(self, (Fr(c),) + (Fr(0),) * (self.d - 1))

    def gen(self):
        if self.d == 1:
            return NFElem(self, (-self.m[0],))
        return NFElem(self, (Fr(0), Fr(1)) + (Fr(0),) * (self.d - 2))

    def reduce(self, a):
        a = list(a)
        d = self.d
        for k in range(len(a) - 1, d - 1, -1):
            c = a[k]
            if c:
                for i in range(d + 1):
                    a[k - d + i] -= c * self.m[i]
        a = a[:d] + [Fr(0)] * (d - len(a))
        return tuple(a)


class NFElem:
    __slots__ = ("F", "c")

    def __init__(self, F, c):
        self.F = F
        self.c = tuple(c)

    def _co(self, o):
        if isinstance(o, NFElem):
            return o
        if isinstance(o, (int, Fr)):
            return self.F(o)
        return NotImplemented

    def __add__(self, o):
        o = self._co(o)
        if o is NotImplemented:
            return NotImplemented
        return NFElem(self.F, tuple(a + b for a, b in zip(self.c, o.c)))
    __radd__ = __add__

    def __neg__(self):
        return NFElem(self.F, tuple(-a for a in self.c))

    def __sub__(self, o):
        o = self._co(o)
        if o is NotImplemented:
            return NotImplemented
        return NFElem(self.F, tuple(a - b for a, b in zip(self.c, o.c)))

    def __rsub__(self, o):
        return (-self) + o

    def __mul__(self, o):
        if isinstance(o, (int, Fr)):
            return NFElem(self.F, tuple(a * o for a in self.c))
        if not isinstance(o, NFElem):
            return NotImplemented
        d = self.F.d
        prod = [Fr(0)] * (2 * d - 1)
        for i, a in enumerate(self.c):
            if a:
                for j, b in enumerate(o.c):
                    if b:
                        prod[i + j] += a * b
        return NFElem(self.F, self.F.reduce(prod))
    __rmul__ = __mul__

    def iszero(self):
        return not any(self.c)

    def __eq__(self, o):
        o = self._co(o)
        return self.c == o.c

    def __hash__(self):
        return hash(self.c)

    def inv(self):
        # solve (mult-by-self matrix) x = e_0 exactly
        d = self.F.d
        cols = []
        for k in range(d):
            e = [Fr(0)] * d
            e[k] = Fr(1)
            cols.append((self * NFElem(self.F, e)).c)
        A = [[cols[k][i] for k in range(d)] + [Fr(1) if i == 0 else Fr(0)] for i in range(d)]
        x = solve_rat(A, d)
        return NFElem(self.F, x)

    def __truediv__(self, o):
        if isinstance(o, (int, Fr)):
            return self * (Fr(1) / Fr(o))
        return self * o.inv()

    def __rtruediv__(self, o):
        return self.inv() * o

    def __repr__(self):
        if self.F.d == 1:
            return str(self.c[0])
        return "(" + " + ".join(f"{c}*{self.F.name}^{i}" for i, c in enumerate(self.c) if c) + ")" if any(self.c) else "0"


def solve_rat(A, n):
    """Gaussian elimination on augmented n x (n+1) rational matrix; returns solution (raises if singular)."""
    A = [row[:] for row in A]
    for col in range(n):
        piv = next((r for r in range(col, n) if A[r][col] != 0), None)
        if piv is None:
            raise ZeroDivisionError("singular")
        A[col], A[piv] = A[piv], A[col]
        p = A[col][col]
        A[col] = [x / p for x in A[col]]
        for r in range(n):
            if r != col and A[r][col] != 0:
                fac = A[r][col]
                A[r] = [x - fac * y for x, y in zip(A[r], A[col])]
    return [A[i][n] for i in range(n)]


def iszero(x):
    if isinstance(x, (int, Fr)):
        return x == 0
    if hasattr(x, "iszero"):
        return x.iszero()
    return x == 0            # e.g. sympy FracElement (exact rational functions)


def inv(x):
    if isinstance(x, (int, Fr)):
        return Fr(1) / x
    if hasattr(x, "inv") and not hasattr(x, "numer"):
        return x.inv()
    return 1 / x


# ---------------------------------------------------------------- truncated power series over a coefficient ring
class PS:
    """Truncated power series sum_{k<N} c_k tau^k; coefficients Fractions or NFElem."""
    __slots__ = ("c", "N", "zero")

    def __init__(self, c, N, zero):
        c = list(c)[:N]
        c += [zero] * (N - len(c))
        self.c = c
        self.N = N
        self.zero = zero

    @staticmethod
    def const(a, N, zero):
        return PS([a], N, zero)

    def _co(self, o):
        if isinstance(o, PS):
            return o
        return PS([o], self.N, self.zero)

    def __add__(self, o):
        o = self._co(o)
        return PS([a + b for a, b in zip(self.c, o.c)], self.N, self.zero)
    __radd__ = __add__

    def __neg__(self):
        return PS([-a for a in self.c], self.N, self.zero)

    def __sub__(self, o):
        o = self._co(o)
        return PS([a - b for a, b in zip(self.c, o.c)], self.N, self.zero)

    def __rsub__(self, o):
        return (-self) + o

    def __mul__(self, o):
        if not isinstance(o, PS):
            return PS([a * o for a in self.c], self.N, self.zero)
        N = self.N
        out = [self.zero] * N
        nz = [k for k in range(N) if not iszero(self.c[k])]
        nzo = [k for k in range(N) if not iszero(o.c[k])]
        for i in nz:
            a = self.c[i]
            for j in nzo:
                if i + j >= N:
                    break
                out[i + j] = out[i + j] + a * o.c[j]
        return PS(out, N, self.zero)
    __rmul__ = __mul__

    def __truediv__(self, o):
        if isinstance(o, PS):
            return self * o.inv()
        return PS([a * inv(o) if not isinstance(o, (int, Fr)) else a / o for a in self.c], self.N, self.zero)

    def inv(self):
        a0 = self.c[0]
        if iszero(a0):
            raise ZeroDivisionError("series not a unit")
        i0 = inv(a0)
        out = [i0]
        for k in range(1, self.N):
            s = self.zero
            for j in range(1, k + 1):
                if not iszero(self.c[j]):
                    s = s + self.c[j] * out[k - j]
            out.append(-(s * i0))
        return PS(out, self.N, self.zero)

    def order(self):
        for k, a in enumerate(self.c):
            if not iszero(a):
                return k
        return None   # zero to the working precision

    def iszero(self):
        return self.order() is None


# ---------------------------------------------------------------- polynomials in t as dicts {exponent: coeff}
def padd(p, q):
    r = dict(p)
    for k, v in q.items():
        r[k] = r[k] + v if k in r else v
    return r


def pscale(p, a):
    return {k: v * a for k, v in p.items()}


def tmul(p, k=1):
    return {e + k: v for e, v in p.items()}


def Jint(p):
    return {e + 1: v * Fr(1, e + 1) for e, v in p.items()}


def lin_shift(p, a):
    """(t - a) * p"""
    return padd(tmul(p), pscale(p, -a) if not isinstance(a, (int, Fr)) else {k: v * (-a) for k, v in p.items()})


def pair(p, q, zero):
    s = zero
    for i, a in p.items():
        for j, b in q.items():
            s = s + a * b * Fr(factorial(i) * factorial(j), factorial(i + j + 1))
    return s


def poly_of(coeffs):
    """[f1..f5] -> {1: f1, ..., 5: f5}"""
    return {i + 1: c for i, c in enumerate(coeffs)}


def eight_forms(lam, f, g, zero):
    F = poly_of(f)
    G = poly_of(g)
    Jf = Jint(F)
    ps = [lin_shift(F, lam), lin_shift(tmul(F), lam), lin_shift(Jf, lam), lin_shift(tmul(F, 2), lam),
          lin_shift(tmul(Jf), lam), Jint(Jf), tmul(Jint(Jf)), Jint(Jint(Jf))]
    return [pair(p, G, zero) for p in ps]


def coupling(f, g, zero):
    """pair(Jf, g), nonzero for a physical A2 pair (lem:central(b))."""
    return pair(Jint(poly_of(f)), poly_of(g), zero)


def SL(lam, g, zero):
    G = poly_of(g)
    h = lin_shift(G, 1 - lam)          # (t - (1 - lam)) g
    return [pair({j: Fr(1)}, h, zero) for j in range(1, 8)]


def det(M, zero, one):
    """Exact determinant by fraction-free-free cofactor expansion (small sizes only)."""
    n = len(M)
    if n == 1:
        return M[0][0]
    s = zero
    for j in range(n):
        if iszero_generic(M[0][j]):
            continue
        minor = [row[:j] + row[j + 1:] for row in M[1:]]
        term = M[0][j] * det(minor, zero, one)
        s = s + term if j % 2 == 0 else s - term
    return s


def iszero_generic(x):
    if isinstance(x, PS):
        return x.iszero()
    return iszero(x)


def Qcut(f, S, zero, one):
    beta = list(f)                            # beta_i = f_{i+1}, i = 0..4
    m = [S[i + 2] * Fr(1, (i + 2) * (i + 3)) for i in range(5)]   # S[k] is S_{k+1}; m_i = S_{i+3}/((i+2)(i+3))
    b = zero
    for i in range(4):
        b = b - beta[i] * m[i + 1]
    t = zero
    for i in range(3):
        t = t + beta[i] * m[i + 2]
    d = zero - beta[4] * t - beta[3] * b
    b4 = beta[4]
    M = [[m[0], m[1], m[2], b4 * m[3]],
         [m[1], m[2], m[3], b4 * m[4]],
         [m[2], m[3], m[4], b],
         [b4 * m[3], b4 * m[4], b, d]]
    return det(M, zero, one)


def QL(lam, f, g, zero, one):
    return Qcut(f, SL(lam, g, zero), zero, one)


def QR(lam, f, g, zero, one):
    """Reflection (lam, f, g) -> (1 - lam, g, f) applied to Q_L."""
    return QL(1 - lam, g, f, zero, one)
