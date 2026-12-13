"""Specs for jl/chartpts.jl: points of the chart curves over the base-point values of the compact shapes
(contents.py: gcd_j Res_u(C, f_j)), outside the chart guards."""
import sys, json, sympy as sp
sys.path.insert(0, '../o14_a2_endcharts_b')
import a2lib
a, b, X = a2lib.a, a2lib.b, sp.Symbol('X')
def terms(p):
    P = sp.Poly(sp.expand(p), a, b)
    return [[int(i), int(j), str(sp.Rational(c).p), str(sp.Rational(c).q)] for (i, j), c in zip(P.monoms(), P.coeffs())]
def cl(p):
    P = sp.Poly(p, X); return [str(sp.Rational(P.coeff_monomial(X**e))) for e in range(P.degree() + 1)]
src = {1: ('chart1_F2_tail2', 'F2', [X - 1, 2 * X - 1]),
       2: ('chart2_F2_tail2', 'F2', [6 * X**2 - 15 * X + 10, 18 * X**3 - 39 * X**2 + 25 * X - 3]),
       3: ('chart3_F4_cons1', 'F4', [X - 1, 2 * X + 1, 18 * X**3 - 39 * X**2 + 25 * X - 3])}
for i, (sname, flag, psis) in src.items():
    rows, h, q, g = a2lib.chart(i)
    dd = json.load(open('../o14_a2_endcharts_b/specs/%s.json' % sname))
    json.dump(dict(name='basepts_chart%d' % i, flag=flag, h=[terms(x) for x in h], q=[terms(x) for x in q],
                   curve=dd['curve'], psis=[cl(p) for p in psis]), open('specs/basepts_chart%d.json' % i, 'w'))
print('ok')
