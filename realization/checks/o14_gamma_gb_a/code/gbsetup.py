"""Gb setup, written independently of cgpt/order14-24/bb/gb (own conventions).

Polynomials in t are lists of coefficients indexed by the power of t (index 0 = constant term).
q = t(t-1)(t-1/2)(t-k), J = integration from 0, g = J^2 q, m = t^2 - s t + p, b = m q,
K = t - 27 t^2 + 225 t^3 - 825 t^4 + 1485 t^5 - 1287 t^6 + 429 t^7 (physical variable).
"""
import sympy as S

k, s, p, c, t = S.symbols('k s p c t')
KC = [0, 1, -27, 225, -825, 1485, -1287, 429]          # K, index = power of t


def poly(expr, n=None):
    """coefficient list of a polynomial in t (index = power)"""
    P = S.Poly(S.expand(expr), t)
    deg = P.degree()
    L = [P.coeff_monomial(t**i) for i in range(deg + 1)]
    if n is not None:
        assert len(L) <= n
        L = L + [S.Integer(0)] * (n - len(L))
    return L


def expr(L):
    return sum(a * t**i for i, a in enumerate(L))


def Jop(e):
    """integral from 0 of an expression in t"""
    return S.integrate(e, (t, 0, t))


q = S.expand(t * (t - 1) * (t - S.Rational(1, 2)) * (t - k))
g = S.expand(Jop(Jop(q)))
m = t**2 - s * t + p
b = S.expand(m * q)
Kt = expr(KC)

# the identity used for mJq in U_7: J(mq) = m Jq - m' J^2 q + 2 J^3 q
assert S.expand(Jop(b) - (m * Jop(q) - S.diff(m, t) * g + 2 * Jop(g))) == 0

d = 36*k**4 - 432*k**3 + 801*k**2 - 315*k + 31
P = -2*k*(306*k**3 - 669*k**2 + 361*k - 39)
Snum = S.cancel(((11682*k**3 - 135441*k**2 + 206868*k + 24123) * P
                 + (198594*k**3 - 353550*k**2 + 123619*k + 105261) * d) / 83669)
assert S.Poly(Snum, k).is_ground is False and all(x.is_integer for x in S.Poly(Snum, k).all_coeffs())
cubic = 18*k**3 - 39*k**2 + 25*k - 3
