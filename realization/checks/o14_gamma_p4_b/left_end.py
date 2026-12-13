"""Checker B: rederive the P4 left end from its defining conditions ([N5], Section 5, 'z >= 11').
Unit variable s (c_4 = c_5 = 1), opening II: q = s(s-1)(s-1/2)(s-k); V = <Jq, (s-y)q>, N_9 = int_0^y,
so int_0^y g = 0 for all g in V + sV + JV (six equations in y, k).  Eliminate k by a lex Groebner basis over Q."""
from sympy import symbols, Rational, integrate, expand, groebner, factor_list, Poly, simplify
s, y, k = symbols('s y k')
q = s*(s-1)*(s-Rational(1, 2))*(s-k)
J = lambda f: integrate(expand(f), (s, 0, s))
V = [J(q), expand((s-y)*q)]
gens = V + [expand(s*v) for v in V] + [J(v) for v in V]
eqs = [expand(integrate(g, (s, 0, y))) for g in gens]
G = groebner(eqs, k, y, order='lex')
print('lex Groebner basis (k > y) of the six equations:')
for g in G.exprs:
    print('  ', factor_list(g))
# saturate by y (y = 0 is excluded: N_9 = int_0^y is not the zero functional)
t = symbols('t')
G2 = groebner(eqs + [t*y - 1], t, k, y, order='lex')
el = [g for g in G2.exprs if not g.has(t)]
print('after saturation by y (eliminate t from <eqs, t*y-1>):')
for g in el:
    print('  ', factor_list(g))
quart = 8*y**4 - 48*y**3 + 109*y**2 - 105*y + 35
kf = -(8*y**3 - 36*y**2 + 49*y - 21)/Rational(7)
print('quartic in ideal-check: every eliminated generator reduces to 0 mod (quartic, k - kf):',
      all(Poly(expand(g.subs(k, kf)), y).rem(Poly(quart, y)).is_zero for g in el))
print('six equations vanish at k = kf modulo the quartic:',
      all(Poly(expand(e.subs(k, kf)), y).rem(Poly(quart, y)).is_zero for e in eqs))
k70 = (-24*y**5 + 96*y**4 - 119*y**3 + 21*y**2 + 35*y)/70
print("[N5]'s form 70k = -24y^5+96y^4-119y^3+21y^2+35y agrees modulo the quartic:",
      Poly(expand(k70 - kf), y).rem(Poly(quart, y)).is_zero)
