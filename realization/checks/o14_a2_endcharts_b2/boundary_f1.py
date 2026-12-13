"""Exact: linear coefficients of h and q on the boundary values (chart 1: a = 1; chart 2: 6a^2 - 15a + 10 = 0),
so every shape h + lam q there has f_1 = 0."""
import sys, sympy as sp
sys.path.insert(0, '../o14_a2_endcharts_b')
import a2lib
a, b = a2lib.a, a2lib.b
out = []
r, h, q, g = a2lib.chart(1)
out.append('chart 1 (I-beta), a = 1: h_1 = %s, q_1 = %s' % (sp.expand(sp.sympify(h[0]).subs(a, 1)), sp.expand(sp.sympify(q[0]).subs(a, 1))))
r, h, q, g = a2lib.chart(2)
out.append('chart 2 (II-alpha), mod 6a^2-15a+10: h_1 = %s, q_1 = %s' % (sp.rem(sp.sympify(h[0]), 6*a**2-15*a+10, a),
           sp.rem(sp.expand(sp.sympify(q[0])), 6*a**2-15*a+10, a)))
print('\n'.join(out)); open('logs/boundary_f1.log', 'w').write('\n'.join(out) + '\n')
