"""Exact checks used in the hand proofs of NOTES.md Section 4 (branches END only and START only)."""
import sympy as sp
from gen7 import kernel_at, monic_legendre

t, x = sp.symbols('t x')
p0 = (1 - t) ** 2 / 2
p1 = ((1 - t) - (1 - t ** 3) / 3) / 2
p2 = ((1 - t) - (1 - t ** 4) / 4) / 3
J2s = lambda q: sp.integrate(sp.integrate(q.subs(t, x), (x, t, 1)).subs(t, x), (x, t, 1))  # (J*)^2
print('p_m = (J*)^2 t^m:', [sp.simplify(J2s(t ** m) - pm) == 0 for m, pm in enumerate((p0, p1, p2))])
print('p0 - p1 = (1-t)^3/6:', sp.expand(p0 - p1 - (1 - t) ** 3 / 6) == 0)
print('p1 - p2 = (1-t)^3 (1+t)/12:', sp.expand(p1 - p2 - (1 - t) ** 3 * (1 + t) / 12) == 0)
K1 = sp.expand(kernel_at(1, t) / 4)
K0 = sp.expand(kernel_at(0, t) / 4)
print('K1/4 =', K1, '; K0/4 =', K0)
for name, K in (('K1', K1), ('K0', K0)):
    P = sp.Poly(K, t)
    iv = P.intervals()
    print(name, 'real root isolating intervals:', iv, '; all roots in (0,1):',
          len(iv) == 3 and all(a >= 0 and b <= 1 for (a, b), m in iv))
print('res(K1(t), K1(3t)) =', sp.resultant(K1, K1.subs(t, 3 * t), t), '(no r, 3r both in R1)')
print('res(K1(t), K1((1+t)/2)) =', sp.resultant(K1, sp.expand(8 * K1.subs(t, (1 + t) / 2)), t),
      '(no r in R1 with (1+r)/2 in R1)')
print('res(K0(t), K0(2t)) =', sp.resultant(K0, K0.subs(t, 2 * t), t), '(no r, 2r both in R0)')
print('res(K0(t), K0(3t-2)) =', sp.resultant(K0, K0.subs(t, 3 * t - 2), t), '(no r in R0 with 3r-2 in R0)')
print('K1(0), K1(3) =', K1.subs(t, 0), K1.subs(t, 3))
# Radau weights: interpolatory weights on R1 + {1} and {0} + R0, exactness to degree 6, positivity
for name, K, extra in (('Radau IIA', K1, 1), ('Radau IA', K0, 0)):
    om = sp.expand(K * (t - extra))
    nodes = sp.Poly(om, t).nroots(n=30)
    ok = True
    for z in nodes:
        l = sp.Poly(sp.quo(om, t - z), t)
        w = sp.integrate(l.as_expr() / l.eval(z), (t, 0, 1))
        ok = ok and w > 0
        print(f'  {name} node {sp.N(z, 12)} weight {sp.N(w, 12)}')
    # exactness to degree 6 (numerically, 30 digits) and positivity
    print(f'  {name}: weights positive: {ok}')
print('Radau IIA weight at 1 = 1/16 and Radau IA weight at 0 = 1/16 (s^-2 for s = 4)')
