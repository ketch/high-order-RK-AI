"""g3a for II at the cubic: the w-quadratic of the Groebner basis has roots {0, eta}, eta from the special relation."""
import sympy as sp
k, w = sp.symbols('k w')
cub = 18*k**3 - 39*k**2 + 25*k - 3
quad = (-18036*k**4*w - 1530*k**4 + 35388*k**3*w + 3315*k**3 - 17955*k**2*w - 2125*k**2 - 544*k*w + 255*k + 425*w**2 - 510*w)
c0 = sp.rem(sp.expand(quad.subs(w, 0)), cub, k)
print('constant term mod cubic:', c0)
a1 = k**2/10800 - k/10800 + sp.Rational(1, 57600)
a2 = -7*k**2/86400 + 37*k/518400 - sp.Rational(1, 86400)
# eta = -a1/a2; check quad(eta) == 0 mod cubic: numerator of quad(-a1/a2)*a2^2
e = sp.expand(sp.numer(sp.together(quad.subs(w, -a1/a2))))
print('quad(eta) mod cubic:', sp.rem(e, cub, k))
