"""msolve variant of s4_v2chart.py: same equations plus T*nz - 1, coefficients reduced mod P,
variables ordered so that all but b are eliminated (msolve -e)."""
import sys, re
import sympy as S
P = int(sys.argv[1])
src = open('v2chart_32003.sing').read()
body = src.split('ideal I = ')[1].split(';')[0]
polys = [S.sympify(x.replace('^', '**')) for x in body.split(',\n')]
T = S.Symbol('T')
k, c, Y, b = S.symbols('k c Y b')
nz = S.expand(k * (k - 1) * c * Y * (Y - c) * (b - 10) * (b - 11) * (b - 12))
polys.append(S.expand(T * nz - 1))
vars_ = S.symbols('T g2 g3 g4 g5 lam X Y c k b')
lines = []
for e in polys:
    p = S.Poly(e, *vars_, domain=S.ZZ)
    terms = []
    for mon, cf in p.terms():
        cfm = int(cf) % P
        if cfm == 0:
            continue
        mono = '*'.join('%s^%d' % (str(v), d) if d > 1 else str(v) for v, d in zip(vars_, mon) if d)
        terms.append(str(cfm) + ('*' + mono if mono else ''))
    s = '+'.join(terms)
    assert '(' not in s and ')' not in s
    lines.append(s)
open('v2chart_%d.ms' % P, 'w').write(','.join(map(str, vars_)) + '\n%d\n' % P + ',\n'.join(lines) + '\n')
print('wrote', len(lines), 'polynomials')
