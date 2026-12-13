"""Checker B for the cuts Q and I (order 14 / 24 stages, A2).  Definitions rebuilt from the text of
cgpt/order14-24/round3.md and interior/end_checks/README.md; nothing is imported from cgpt/.

Notation (all polynomials in the local time t):
  J p(t) = int_0^t p                      (integration from 0)
  S      = the stage-eleven functional, S(t^j) = S_j, 1 <= j <= 7 (defined on t*P_6)
  H(p)   = S((t-G) p), so H_j = H(t^j) = S_{j+1} - G S_j, 1 <= j <= 6       (G: double stage-10/11 node)
  Hk     = 3x4 Hankel matrix (H_{1+i+j}), i = 0..2, j = 0..3
  P_G    = sum_j p_j t^j, p_j = (-1)^j det(Hk without column j)   (signed cofactor cubic)
  D = 2 S(J^2(t^2 P_G)), E = S(J^2(t P_G)), U = 2 H(J(t^2 P_G)), V = H(J(t P_G))
  F = D V - E U, B = sum_i p_i D^i E^(3-i)
  J4 = det(S_{1+i+j}), i, j = 0..3
  Res(F,B) at prescribed degrees (7, 12) in G, Res(D,E) at (3, 3).
Common-quartic cut: F4(x) = f(t)/t = a0 + ... + a4 x^4, mu(x^i) = m_i = S(J^2 t^(i+1)) = S_{i+3}/((i+2)(i+3)),
  L(G) = mu((F4(x) - F4(G))/(x - G)),  M = the 4x4 matrix of round3.md, Q = det M.
"""
from fractions import Fraction
from math import factorial
import sympy as sp

t = sp.Symbol('t')
Ssym = sp.symbols('S1:8')
G, c, Y, X, lam = sp.symbols('G c Y X lam')


def Jt(p):
    return sp.integrate(sp.expand(p), (t, 0, t))


def coeff_list(p, lo, hi):
    P = sp.Poly(sp.expand(p), t)
    d = {m[0]: co for m, co in zip(P.monoms(), P.coeffs())}
    for e in d:
        if e < lo or e > hi:
            raise ValueError('power %d outside %d..%d' % (e, lo, hi))
    return [d.get(e, 0) for e in range(lo, hi + 1)]


def Sfun(p, S):
    """S(p) for p with zero constant term and degree <= 7; S = (S_1..S_7)"""
    cl = coeff_list(p, 1, 7)
    return sp.expand(sum(ci * si for ci, si in zip(cl, S)))


def Hfun(p, S, g=G):
    return Sfun((t - g) * p, S)


def hankel3x4(S, g=G):
    Hs = [sp.expand(S[j] - g * S[j - 1]) for j in range(1, 7)]   # Hs[k] = H_{k+1}
    return sp.Matrix(3, 4, lambda i, j: Hs[i + j])


def cofactor_cubic(S, g=G):
    Hk = hankel3x4(S, g)
    p = []
    for j in range(4):
        sub = Hk[:, [k for k in range(4) if k != j]]
        p.append(sp.expand((-1) ** j * sub.det(method='berkowitz')))
    return p


def DEUV(S, g=G, p=None):
    if p is None:
        p = cofactor_cubic(S, g)
    P = sum(pj * t ** j for j, pj in enumerate(p))
    D = 2 * Sfun(Jt(Jt(t ** 2 * P)), S)
    E = Sfun(Jt(Jt(t * P)), S)
    U = 2 * Hfun(Jt(t ** 2 * P), S, g)
    V = Hfun(Jt(t * P), S, g)
    return [sp.expand(z) for z in (D, E, U, V)], p


def J4(S):
    return sp.Matrix(4, 4, lambda i, j: S[i + j]).det(method='berkowitz')


# ------------------------------------------------------------ exact integer/rational univariate tools
def sylvester_det(f, g, m, n):
    """homogeneous resultant of f (degree m) and g (degree n), given as coefficient lists
    (index = power) of length m+1 and n+1 (zero-padded); entries Fractions or ints"""
    N = m + n
    rows = []
    for i in range(n):
        r = [0] * N
        for k in range(m + 1):
            r[i + k] = f[m - k]
        rows.append(r)
    for i in range(m):
        r = [0] * N
        for k in range(n + 1):
            r[i + k] = g[n - k]
        rows.append(r)
    return det_frac(rows)


def det_frac(rows):
    """exact determinant of a square matrix of Fractions/ints (fraction-free Bareiss on a common denominator)"""
    from math import lcm
    n = len(rows)
    den = 1
    for r in rows:
        for x in r:
            if isinstance(x, Fraction):
                den = lcm(den, x.denominator)
    A = [[int(Fraction(x) * den) for x in r] for r in rows]
    sign = 1
    prev = 1
    for k in range(n - 1):
        if A[k][k] == 0:
            piv = None
            for i in range(k + 1, n):
                if A[i][k] != 0:
                    piv = i
                    break
            if piv is None:
                return Fraction(0)
            A[k], A[piv] = A[piv], A[k]
            sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                A[i][j] = (A[i][j] * A[k][k] - A[i][k] * A[k][j]) // prev
        prev = A[k][k]
    return Fraction(sign * A[n - 1][n - 1], den ** n)


def interpolate(xs, ys):
    """Newton interpolation over Q; returns coefficient list (index = power)"""
    n = len(xs)
    coef = [Fraction(y) for y in ys]
    for j in range(1, n):
        for i in range(n - 1, j - 1, -1):
            coef[i] = (coef[i] - coef[i - 1]) / (xs[i] - xs[i - j])
    poly = [Fraction(0)] * n
    for i in range(n - 1, -1, -1):
        # poly = poly*(x - xs[i]) + coef[i]
        new = [Fraction(0)] * n
        for k in range(n - 1):
            new[k + 1] += poly[k]
            new[k] -= poly[k] * xs[i]
        new[0] += coef[i]
        poly = new
    while len(poly) > 1 and poly[-1] == 0:
        poly.pop()
    return poly


def pmul(a, b):
    r = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                r[i + j] += x * y
    return r


def ppow(a, k):
    r = [Fraction(1)]
    for _ in range(k):
        r = pmul(r, a)
    return r


def pdivmod(a, b):
    a = list(a)
    q = [Fraction(0)] * max(1, len(a) - len(b) + 1)
    while len(a) >= len(b) and any(a):
        if a[-1] == 0:
            a.pop()
            continue
        k = len(a) - len(b)
        co = a[-1] / b[-1]
        q[k] = co
        for i, y in enumerate(b):
            a[i + k] -= co * y
        a.pop()
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return q, a


def peval(a, x):
    r = Fraction(0)
    for co in reversed(a):
        r = r * x + co
    return r


def deg(a):
    d = len(a) - 1
    while d > 0 and a[d] == 0:
        d -= 1
    return d if (d > 0 or a[0] != 0) else -1


# ------------------------------------------------------------ numeric evaluation of the circuit at one S
def _polyG(expr):
    """sympy polynomial in G with rational coefficients -> Fraction list"""
    P = sp.Poly(sp.expand(expr), G)
    d = {m[0]: Fraction(int(sp.numer(co)), int(sp.denom(co))) for m, co in zip(P.monoms(), P.coeffs())}
    if not d:
        return [Fraction(0)]
    return [d.get(e, Fraction(0)) for e in range(max(d) + 1)]


def circuit_at(Svals):
    """D, E, U, V, F, B, p as polynomials in G (Fraction lists) and J4, at a rational point S"""
    Sr = [sp.Rational(x.numerator, x.denominator) for x in map(Fraction, Svals)]
    (D, E, U, V), p = DEUV(Sr)
    F = sp.expand(D * V - E * U)
    B = sp.expand(sum(p[i] * D ** i * E ** (3 - i) for i in range(4)))
    out = {k: _polyG(v) for k, v in dict(D=D, E=E, U=U, V=V, F=F, B=B).items()}
    out['p'] = [_polyG(z) for z in p]
    out['J4'] = Fraction(str(J4(Sr)))
    return out


def pad(a, n):
    a = list(a) + [Fraction(0)] * (n + 1 - len(a))
    if len(a) > n + 1 and any(a[n + 1:]):
        raise ValueError('degree exceeds prescribed degree')
    return a[:n + 1]


def resultants_at(Svals):
    """Res(F,B) at degrees (7,12), Res(D,E) at (3,3), and J4, at a rational point S"""
    C = circuit_at(Svals)
    return (sylvester_det(pad(C['F'], 7), pad(C['B'], 12), 7, 12),
            sylvester_det(pad(C['D'], 3), pad(C['E'], 3), 3, 3), C['J4'])
