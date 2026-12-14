"""Small exact library for the d_4 = 4 check (own code; nothing imported from other folders).

Functionals on V_k = t P_{k-1} are lists [N(t), N(t^2), ..., N(t^k)].
Polynomials are sympy expressions in t.
"""
import sympy as sp

t = sp.symbols('t')


def J(f):
    """Integral from 0."""
    return sp.integrate(sp.expand(f), (t, 0, t))


def coeffs(f, k):
    """Coefficients of t^1..t^k of f (asserts f(0) = 0 and deg f <= k)."""
    P = sp.Poly(sp.expand(f), t)
    d = P.degree()
    assert d <= k, (f, k)
    c = [P.coeff_monomial(t**j) for j in range(0, k + 1)]
    assert sp.simplify(c[0]) == 0, ('constant term', f)
    return c[1:]


def apply(N, f):
    """N(f) for f in V_k, k = len(N)."""
    c = coeffs(f, len(N))
    return sp.expand(sum(ci * Ni for ci, Ni in zip(c, N)))


# standard functionals on V_k
def ev(a, k):
    a = sp.sympify(a)
    return [a**j for j in range(1, k + 1)]


def d1(a, k):
    a = sp.sympify(a)
    return [j * a**(j - 1) for j in range(1, k + 1)]


def d2(a, k):
    a = sp.sympify(a)
    return [sp.Integer(0) if j < 2 else j * (j - 1) * a**(j - 2) for j in range(1, k + 1)]


def integ(a, k):
    return [a**(j + 1) / sp.Integer(j + 1) for j in range(1, k + 1)]


def integw(a, k):
    """f -> int_0^a (a - t) f(t) dt."""
    return [a**(j + 2) / sp.Integer((j + 1) * (j + 2)) for j in range(1, k + 1)]


def compJ(N):
    """N o J on V_{k-1}."""
    k = len(N)
    return [N[j] / sp.Integer(j + 1) for j in range(1, k)]  # (N o J)(t^j) = N(t^{j+1})/(j+1)


def compT(N, c):
    """N o (t - c) on V_{k-1}."""
    k = len(N)
    return [N[j] - c * N[j - 1] for j in range(1, k)]


def restrict(N, k):
    return list(N[:k])


def mat_of_polys(polys, k):
    """Columns = coefficient vectors (t^1..t^k) of polys."""
    return sp.Matrix([[c for c in coeffs(f, k)] for f in polys]).T


def mat_of_polys_lo(polys, lo, hi):
    """Columns = coefficient vectors (t^lo..t^hi); asserts lower coefficients vanish."""
    rows = []
    for f in polys:
        P = sp.Poly(sp.expand(f), t)
        assert P.degree() <= hi, f
        for j in range(0, lo):
            assert sp.simplify(P.coeff_monomial(t**j)) == 0, ('low coefficient', f, j)
        rows.append([P.coeff_monomial(t**j) for j in range(lo, hi + 1)])
    return sp.Matrix(rows).T


def minors(M, r):
    """All r x r minors of M (as expanded expressions)."""
    from itertools import combinations
    out = []
    for R in combinations(range(M.rows), r):
        for C in combinations(range(M.cols), r):
            out.append(sp.expand(M.extract(list(R), list(C)).det()))
    return out


def polygcd(exprs, var):
    g = sp.Integer(0)
    for e in exprs:
        g = sp.gcd(g, sp.Poly(e, var).as_expr()) if e != 0 else g
    return sp.factor(g)
