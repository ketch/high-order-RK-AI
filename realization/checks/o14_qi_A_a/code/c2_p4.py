"""Q1/P4: gamma, opening II, z >= 11 => c_10 = c_9 = y, N_9 = int_0^y kills V+JV+tV (V = <Jq,(t-y)q>).
Eliminate: expect 8y^4-48y^3+109y^2-105y+35 = 0 and 7k = -(8y^3-36y^2+49y-21). Exact (sympy Groebner over Q)."""
import sympy as sp
from lib import t, J, qII, K
k, y = sp.symbols('k y')
q = qII(k)
a = J(q); b = sp.expand((t - y)*q)
gens = [a, b, J(a), sp.expand(t*a), sp.expand(t*b)]
eqs = [sp.factor(sp.integrate(g, (t, 0, y))) for g in gens]
for e in eqs:
    print('int_0^y g =', e)
# remove the factor y^m (y = 0 excluded: N_9 would be 0) and k-factors? keep k (k != 0,1 are opening guards)
eqs2 = []
for e in eqs:
    n = sp.numer(sp.together(e))
    n = sp.factor(n)
    # divide by the full power of y
    p = sp.Poly(sp.expand(n), y, k)
    while all(m[0] > 0 for m in p.monoms()):
        p = sp.Poly(sp.expand(p.as_expr()/y), y, k)
    eqs2.append(p.as_expr())
GB = sp.groebner(eqs2, k, y, order='lex')
print('Groebner basis (lex k > y):')
for g in GB.exprs:
    print('  ', sp.factor(g))
quart = 8*y**4 - 48*y**3 + 109*y**2 - 105*y + 35
print('quartic irreducible:', sp.Poly(quart, y).is_irreducible)
# compare with N5's 70k = -24y^5+96y^4-119y^3+21y^2+35y modulo the quartic
print('N5 form minus P4-notes form, mod quartic:',
      sp.rem(sp.expand((-24*y**5+96*y**4-119*y**3+21*y**2+35*y)/70 - (-(8*y**3-36*y**2+49*y-21))/7), quart, y))
# k is not a root of the cubic and k != 0, 1 at these points: norms
cub = 18*k**3 - 39*k**2 + 25*k - 3
kk = -(8*y**3 - 36*y**2 + 49*y - 21)/sp.Integer(7)
for nm, e in [('cubic(k)', cub), ('k', k), ('k-1', k - 1), ('k-1/2', k - sp.Rational(1, 2))]:
    r = sp.resultant(quart, sp.numer(sp.together(e.subs(k, kk))), y)
    print(f'Res_y(quartic, {nm}(k(y))) =', r)
# K(c y) = 0 needs a root Y = c y of K/t: fine for any y != 0. Real roots of quartic?
print('real roots of quartic:', sp.Poly(quart, y).count_roots())
