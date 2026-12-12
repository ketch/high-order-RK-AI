"""Shared exact polynomial tools for the check (own code; nothing imported from cgpt/).

Polynomials are dicts or lists of Fractions / sympy numbers indexed by the power of t.
B(f,g) = int_0^1 f(t) g(1-t) dt, so B(t^i,t^j) = i! j! / (i+j+1)!.
J f = int_0^t f,  (t f)(t) = t f(t).
"""
from fractions import Fraction as Fr
from math import factorial
import sympy as sp

t = sp.symbols('t')


def Bmono(i, j):
    return sp.Rational(factorial(i) * factorial(j), factorial(i + j + 1))


def coeffs(p, n=None):
    """coefficient list of sympy polynomial p in t, low to high."""
    P = sp.Poly(sp.expand(p), t)
    d = P.degree() if P.degree() >= 0 else 0
    L = [P.coeff_monomial(t**k) for k in range(d + 1)]
    if n is not None:
        L = L + [0] * (n - len(L))
    return L


def B(f, g):
    """bilinear pairing of two sympy polynomials in t (coefficients may be symbolic)."""
    cf, cg = coeffs(f), coeffs(g)
    return sp.expand(sum(a * b * Bmono(i, j) for i, a in enumerate(cf) for j, b in enumerate(cg) if a != 0 and b != 0))


def J(f):
    return sp.integrate(sp.expand(f), (t, 0, t))


# end polynomial K of Section 1, recomputed in kernel(): kept here for comparison only
K_README = t - 27*t**2 + 225*t**3 - 825*t**4 + 1485*t**5 - 1287*t**6 + 429*t**7


def kernel_K():
    """element of V_7 = t P_6 killing V_6 = t P_5 under B, normalized K'(0)=1."""
    k = sp.symbols('k1:8')
    K = sum(k[i] * t**(i + 1) for i in range(7))
    eqs = [B(K, t**j) for j in range(1, 7)]
    M = sp.Matrix([[sp.diff(e, kk) for kk in k] for e in eqs])
    ns = M.nullspace()
    assert len(ns) == 1, len(ns)
    v = ns[0] / ns[0][0]
    return sp.expand(sum(v[i] * t**(i + 1) for i in range(7))), M.rank()
