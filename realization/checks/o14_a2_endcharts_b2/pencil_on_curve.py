"""Exact: does the cubic pencil point set of chart 2 F2 lie on the (48,7) chart curve? And the a-polynomial of the set."""
import json, sympy as sp
a, b = sp.symbols('a b')
dd = json.load(open('../o14_a2_endcharts_b/specs/chart2_F2_tail2.json'))
Cab = sum(sp.Rational(int(n), int(e)) * a**i * b**j for i, j, n, e in dd['curve'])
m = 137781*b**3 - 181035*b**2 - 18750*b - 5500
aofb = (-122472*b**2 + 122175*b + 88350) / sp.Integer(83450)
v = sp.rem(sp.expand(sp.numer(sp.together(Cab.subs(a, aofb)))), m, b)
pa = sp.factor(sp.resultant(m, 83450*a - (-122472*b**2 + 122175*b + 88350), b))
out = ['chart 2 cubic pencil point set: C_ab vanishes there: %s; a-polynomial: %s' % (v == 0, pa)]
print(out[0]); open('logs/pencil_on_curve.log', 'w').write(out[0] + '\n')
