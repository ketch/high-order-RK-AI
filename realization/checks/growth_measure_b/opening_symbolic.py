# Symbolic check of the opening in the distinct-node U-game (my own derivation, see CHECK.md).
# After stage 1 (node 0, ev_0), stage 2 (order 1), stage 3 (order 2, functional with kernel span{g} in tP_1),
# stage 4 (order 3, node x4; forced K = W = span{Jg, (t-x4) g}), a stage 5 of order 4 with node x5
# needs dim(J U_3 + (t-x5) U_3) <= 3 inside U_4 = tP_3, i.e. det D = 0.
import sympy as sp
t, s, a, b, x4, x5, y = sp.symbols('t s a b x4 x5 y')
g = a*t + b*t**2
J = lambda f: sp.integrate(f.subs(t, s), (s, 0, t))
U3 = [J(g), sp.expand((t - x4)*g)]
W = [J(U3[0]), J(U3[1]), sp.expand((t - x5)*U3[0]), sp.expand((t - x5)*U3[1])]
M = sp.Matrix([[sp.Poly(w, t).coeff_monomial(t**i) for i in range(1, 5)] for w in W])
D = sp.factor(M.det())
print('det D =', D)
# repeated node y = x4 = x5: U^(y)_3 = tP_2 (rows of order 3 on stages 1..3 have only ev_0)
# condition: J U_3 inside (t-y) t P_2, i.e. both elements of J U_3 vanish at y
U3y = [J(g), sp.expand((t - y)*g)]
conds = [sp.factor(J(u).subs(t, y)) for u in U3y]
print('repeated node: values at y of J U_3 =', conds)
