"""Own library for check B of README Section 8 (order 14, 24 stages).

Written from the README text and the opening notes; it does not import ChatGPT's programs.
Conventions: B(t^i, t^j) = i! j!/(i+j+1)!, J = integral from 0, physical endpoint quintic
f(t) = k^5 F(t/k), F_m = 1, F_{i+1} = (i-5)(i+8-b)/((i+1)(i+1-m)) F_i.
"""
from math import factorial
import sympy as S

b, k, t, c, y, Y, X, G = S.symbols('b k t c y Y X G')


def Fcoef(m, bb=b):
    """Coefficients F_0..F_5 (list, rational functions of b) of the endpoint shape."""
    F = [S.Integer(0)] * 6
    F[m] = S.Integer(1)
    for i in range(m, 5):
        F[i + 1] = S.expand(S.Rational(1, (i + 1) * (i + 1 - m)) * (i - 5) * (i + 8 - bb) * F[i])
    return F


def Fpoly(m, bb=b, var=t):
    return sum(a * var**i for i, a in enumerate(Fcoef(m, bb)))


def Jt(p, var=t):
    return S.integrate(p, (var, 0, var))


def Bpair(p, q, var=t):
    """B(p, q) = int_0^1 p(t) q(1-t) dt, via B(t^i,t^j) = i! j!/(i+j+1)!."""
    P = S.Poly(S.expand(p), var)
    Q = S.Poly(S.expand(q), var)
    s = 0
    for (i,), a in P.terms():
        for (j,), bq in Q.terms():
            s += a * bq * S.Rational(factorial(i) * factorial(j), factorial(i + j + 1))
    return S.expand(s)


def phys(m):
    """Physical coefficient list f_i = k^(5-i) F_i."""
    return [S.expand(k**(5 - i) * a) for i, a in enumerate(Fcoef(m))]


def middle_rows(fl, pairs=((0, 1), (1, 1), (2, 1), (0, 2), (1, 2), (0, 3))):
    """Rows B(t^a J^d f, t^j), j=1..5, for the listed (a,d)."""
    rows = []
    for a, d in pairs:
        row = []
        for j in range(1, 6):
            s = 0
            for i, fi in enumerate(fl):
                if fi == 0:
                    continue
                # J^d t^i = i!/(i+d)! t^(i+d); times t^a; pair with t^j
                n = i + d + a
                s += fi * S.Rational(factorial(i), factorial(i + d)) * S.Rational(
                    factorial(n) * factorial(j), factorial(n + j + 1))
            row.append(S.expand(s))
        rows.append(row)
    return rows


def prim(e, gens):
    p = S.Poly(S.expand(e), *gens, domain=S.QQ)
    _, p = p.clear_denoms(convert=True)
    return p.primitive()[1]
