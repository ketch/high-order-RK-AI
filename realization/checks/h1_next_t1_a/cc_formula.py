"""cc_formula.py -- checker A: the formulas of h1_t1 Summary item 1 for ex/cc_2_8.json (sympy, exact)."""
import json, sympy as sp
t = sp.Symbol('t')
rows = json.load(open('../../h1_t1/ex/cc_2_8.json'))
P = [sum(sp.Integer(a) * t ** (j + 1) for j, a in enumerate(r)) for r in rows]
w = t**2 - 14*t**3 + 70*t**4 - 168*t**5 + 210*t**6 - 132*t**7 + 33*t**8
g = sp.expand(t * sp.diff(w, t) - 2 * w)
print('row0 = w:', sp.expand(P[0] - w) == 0, '| row1 = g:', sp.expand(P[1] - g) == 0, '| row2 = w\':', sp.expand(P[2] - sp.diff(w, t)) == 0,
      '| row3 = g\':', sp.expand(P[3] - sp.diff(g, t)) == 0, '| row4 = g\'\' + 42 w\':', sp.expand(P[4] - sp.diff(g, t, 2) - 42 * sp.diff(w, t)) == 0)
# (t - c) g' = gam w + del g with c = 1
gm, de = sp.symbols('gm de')
sol = sp.solve(sp.Poly(sp.expand((t - 1) * sp.diff(g, t) - gm * w - de * g), t).all_coeffs(), [gm, de], dict=True)
print('(t - 1) g\' = gamma w + delta g:', sol)
# s2 (t - 3) in Q_1(U) = span(w, g, Jw, Jg, t w, t g)
J = lambda p: sp.integrate(p, (t, 0, t))
Q = [w, g, J(w), J(g), t * w, t * g]
q = sp.expand(P[5] * (t - 3))
cs = sp.symbols('k0:6')
eqs = sp.Poly(sp.expand(q - sum(c * b for c, b in zip(cs, Q))), t).all_coeffs()
print('s2 (t - 3) in Q_1(U):', bool(sp.solve(eqs, cs, dict=True)), '| q(3) = 0 trivially; s2 =', P[5])
