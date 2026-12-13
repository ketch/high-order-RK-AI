"""Small exact helpers (sympy) for the check of the order-14 gamma / d_4 inputs.

Polynomials are sympy expressions in t. J = integration from 0. B(f,g) = int_0^1 f(1-t) g(t) dt.
K = annihilator of V_6 = tP_5 in V_7 = tP_6 for B, normalized K'(0) = 1.
"""
import sympy as sp

t = sp.symbols('t')


def J(f):
    return sp.integrate(sp.expand(f), (t, 0, t))


def Bp(f, g):
    return sp.integrate(sp.expand(f.subs(t, 1 - t) * g), (t, 0, 1))


def coeffs(f, lo, hi):
    """coefficients of t^lo..t^hi (asserts nothing outside)."""
    p = sp.Poly(sp.expand(f), t)
    d = p.as_dict()
    for (e,), c in d.items():
        assert lo <= e <= hi, (e, lo, hi, f)
    return [p.coeff_monomial(t**e) for e in range(lo, hi + 1)]


def mat(polys, lo, hi):
    return sp.Matrix([coeffs(f, lo, hi) for f in polys])


K = t - 27*t**2 + 225*t**3 - 825*t**4 + 1485*t**5 - 1287*t**6 + 429*t**7


def check_K():
    """K pairs to zero with V_6 and has K'(0) = 1; K/t has roots symmetric about 1/2."""
    for j in range(1, 7):
        assert Bp(t**j, K) == 0
    assert sp.diff(K, t).subs(t, 0) == 1
    L = sp.expand(K / t)
    Ls = sp.expand(L.subs(t, 1 - t))
    # symmetric roots <=> L(1-t) = +-L(t)
    return sp.simplify(Ls - L) == 0 or sp.simplify(Ls + L) == 0


def Q2(v):
    return [v, t*v, t**2*v, J(v), t*J(v), J(J(v))]


def qI():
    return t**2*(t - 1)**2


def qII(k):
    return t*(t - 1)*(t - sp.Rational(1, 2))*(t - k)


def qD():
    return t*(t - 1)*(5*t**2 - 5*t + 1)
