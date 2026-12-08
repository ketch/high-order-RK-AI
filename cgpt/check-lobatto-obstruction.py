"""Exact independent elimination for the two-seed DIRK order-16 obstruction."""
import sympy as s

a, b, y = s.symbols("a b y")
N = 7
P = s.Poly(s.diff(s.legendre(N + 1, y), y), y).monic().as_expr()
# On P(b)=0 the divided difference is the polynomial quotient at b.
D = s.cancel((P - P.subs(y, b))/(y-b))
F = s.integrate((1+y)*D, (y, -1, a))
R = s.resultant(P.subs(y, a), F, a)
assert s.gcd(s.Poly(R, b), s.Poly(P.subs(y, b), b)).degree() == 0
print("Exact check: all 49 ordered pairs give nonzero integrals, including the diagonal.")
