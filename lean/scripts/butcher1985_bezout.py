"""Bezout certificates for the polynomial-in-n facts of Butcher (1985), case 0 (pp. 529-530).

For polynomials p, q in Z[n][x] we compute U, V in Z[n][x] and r in Z[n] with U p + V q = r
(r = resultant up to a constant), check the identity by expansion, and print everything.
Also checks that every factor of r is nonzero at natural numbers n (finite range plus positive
coefficients after a shift).   Run: python3 butcher1985_bezout.py > butcher1985_bezout.log
"""
import sympy as sp

n, x, m = sp.symbols('n x m')
p = (n + 8) * (n + 7) * (n + 6) * x ** 3 - 12 * (n + 7) * (n + 6) * x ** 2 + 36 * (n + 6) * x - 24
quint = (2 * (8 + n) ** 2 * (7 + n) ** 3 * (6 + n) * x ** 5 - (284 + 37 * n) * (8 + n) * (7 + n) ** 2 * (6 + n) * x ** 4
         + 6 * (321 + 43 * n) * (8 + n) * (7 + n) * (6 + n) * x ** 3 - 18 * (294 + 47 * n) * (8 + n) * (7 + n) * x ** 2
         + 180 * (50 + 7 * n) * (7 + n) * x - 600 * (8 + n))
beta = (n ** 3 + 21 * n ** 2 + 146 * n + 336) * x ** 2 - (8 * n ** 2 + 96 * n + 280) * x + 8 * n + 40


def bezout(f, g, name):
    F = sp.Poly(f, x, domain='QQ(n)')
    G = sp.Poly(g, x, domain='QQ(n)')
    s, t, h = sp.gcdex(F, G)
    assert h == sp.Poly(1, x, domain='QQ(n)')
    # clear denominators: U f + V g = r with U, V in Z[n][x], r in Z[n]
    den = sp.lcm([sp.denom(sp.together(cf)) for cf in s.all_coeffs() + t.all_coeffs()])
    U = sp.expand(sp.together(s.as_expr() * den))
    V = sp.expand(sp.together(t.as_expr() * den))
    r = sp.expand(den)
    # remove common integer content
    cont = sp.gcd_list([sp.Poly(U, x, n).content() if False else 0] + [r])
    lhs = sp.expand(U * f + V * g)
    assert sp.expand(lhs - r) == 0, 'identity fails'
    print(f'=== {name}: U*p1 + V*p2 = r, identity verified by expansion')
    print('r =', sp.factor(r))
    print('U =', sp.collect(U, x))
    print('V =', sp.collect(V, x))
    return U, V, r


def nonvanishing_natural(poly, name, N0=None):
    """poly in Z[n]: check poly(k) != 0 for k < N0 directly and all coefficients of poly(m + N0) > 0."""
    poly = sp.Poly(poly, n)
    if N0 is None:
        N0 = 0
        while not all(cf > 0 for cf in sp.Poly(poly.as_expr().subs(n, m + N0), m).all_coeffs()) \
                and not all(cf < 0 for cf in sp.Poly(poly.as_expr().subs(n, m + N0), m).all_coeffs()):
            N0 += 1
    vals = [poly.eval(k) for k in range(N0)]
    shifted = sp.Poly(poly.as_expr().subs(n, m + N0), m)
    print(f'{name}: values at n = 0..{N0-1}: {vals}; coefficients of {name}(m+{N0}): {shifted.all_coeffs()}')
    assert all(v != 0 for v in vals)
    cfs = shifted.all_coeffs()
    assert all(cf > 0 for cf in cfs) or all(cf < 0 for cf in cfs)


if __name__ == '__main__':
    U, V, r = bezout(p, quint, 'p (cubic, x = -2S/R root) vs Butcher quintic')
    print()
    U2, V2, r2 = bezout(p, beta, 'p vs beta (coefficient of Q in (3.11) after elimination)')
    print()
    g = 17 * n ** 3 - 5 * n ** 2 - 680 * n - 1600
    print('g(7), g(8) =', g.subs(n, 7), g.subs(n, 8))
    nonvanishing_natural(g, 'g')
    for fac, _ in sp.factor_list(r)[1] + sp.factor_list(r2)[1]:
        if fac.has(n):
            nonvanishing_natural(fac, str(fac))
    print('all certificate checks passed')
