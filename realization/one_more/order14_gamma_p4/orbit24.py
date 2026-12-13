"""P4 base facts with sympy, exact over Q: (1) eliminating k from int_0^y g = 0 for g in V + sV + JV
(V = <Jq, (s-y)q>, q = s(s-1)(s-1/2)(s-k)) gives the quartic in y and k linear in y; (2) the quartic and K/t are
irreducible and the 24 pairs (y, Y) form one Galois orbit (Res_y(quartic(y), K(theta - lam*y)) irreducible)."""
import sympy as sp
t, k, y, u, Y, th = sp.symbols('t k y u Y th')
J = lambda g: sp.integrate(sp.expand(g), (t, 0, t))
q = t*(t-1)*(t-sp.Rational(1, 2))*(t-k); a = J(q); b = (t-y)*q
E = [sp.numer(sp.together(sp.expand(J(g).subs(t, y)))) for g in (a, t*a, J(a), b, t*b, J(b))]
G = sp.groebner(E + [u*k*(k-1)*y-1], u, k, y, order='lex')
print('elimination (k != 0, 1, y != 0):', [sp.factor(g) for g in G.exprs if not g.has(u)])
q4 = 8*y**4-48*y**3+109*y**2-105*y+35
Kt = sum(c*Y**i for i, c in enumerate([1, -27, 225, -825, 1485, -1287, 429]))
print('quartic:', sp.factor_list(q4)[1], '| K/t:', sp.factor_list(Kt)[1])
for lam in (1, 2, 3):
    R = sp.Poly(sp.resultant(q4, sp.expand(Kt.subs(Y, th - lam*y)), y), th)
    print('theta = %d y + Y:' % lam, 'degree', R.degree(), 'factor degrees', [f.degree() for f, m in sp.factor_list(R)[1]])
