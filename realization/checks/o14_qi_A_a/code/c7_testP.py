"""testP: for a root Y of K/t, u* = K/(t-Y) in V_6 satisfies int_0^1 f(1-t) u*(t) dt = const * f(1-Y) for all f in V_7,
and 1-Y is again a root of K/t. Exact over Q(Y) modulo the minimal polynomial (K/t irreducible)."""
import sympy as sp
from lib import t, K
Y = sp.symbols('Y')
L = sp.expand(K/t)
print('K/t irreducible:', sp.Poly(L, t).is_irreducible)
print('L(1-t) = L(t):', sp.expand(L.subs(t, 1 - t) - L) == 0)
LY = L.subs(t, Y)
ustar = sp.expand(sp.div(sp.Poly(K, t), sp.Poly(t - Y, t))[0].as_expr())   # quotient; remainder K(Y) = 0 mod LY
rem = sp.div(sp.Poly(K, t), sp.Poly(t - Y, t))[1].as_expr()
print('remainder K(Y) mod L(Y):', sp.rem(sp.expand(rem), LY, Y))
vals = []
for j in range(1, 8):
    lhs = sp.integrate(sp.expand((1 - t)**j * ustar), (t, 0, 1))
    vals.append((lhs, (1 - Y)**j))
# ratio constant: lhs_j * (1-Y)^1 - lhs_1 * (1-Y)^j == 0 mod L(Y)
ok = all(sp.rem(sp.expand(l*(1 - Y) - vals[0][0]*r), LY, Y) == 0 for l, r in vals)
print('B(t^j, u*) proportional to (1-Y)^j for j = 1..7 (mod L(Y)):', ok)
print('constant B(t, u*)/(1-Y) nonzero mod L:', sp.rem(sp.expand(vals[0][0]), LY, Y) != 0)
