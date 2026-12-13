"""Exact checks [X]: components on which f_1 or f_5 vanishes identically (excluded by f_1 f_5 != 0), and the
plane coefficients h_1, q_1 on the vertical lines (README boundary identities)."""
import json, glob
import sympy as sp
from a2lib import *
a, b = sp.symbols('a b')
lam = sp.symbols('lam')

def poly_of(terms):
    return sum(sp.Rational(int(n), int(d)) * a**i * b**j for i, j, n, d in terms)

def divides(C, F):
    if F == 0:
        return True
    G = sp.groebner([C], a, b, order='lex')
    return G.reduce(sp.expand(F))[1] == 0

for f in sorted(glob.glob('specs/*.json')):
    s = json.load(open(f))
    C = poly_of(s['curve'])
    fs = [poly_of(x) for x in s['fstar']]
    d1 = divides(C, fs[0]); d5 = divides(C, fs[4])
    print('%-28s f*_1 = 0 on C: %-5s  f*_5 = 0 on C: %-5s  all f* = 0 on C: %s' % (
        s['name'], d1, d5, all(divides(C, x) for x in fs)))

# vertical lines: h_1, q_1 there (plane coefficients), charts 1 (a = 1) and 2 (6a^2-15a+10 = 0)
for i, cond in ((1, a - 1), (2, 6 * a**2 - 15 * a + 10), (1, 2 * a - 1)):
    rows, hl, ql, g = chart(i)
    r = lambda e: sp.factor(sp.rem(sp.expand(sp.together(e) * sp.denom(sp.together(e))), cond, a)) if sp.denom(sp.together(e)) != 1 else sp.factor(sp.rem(sp.expand(e), cond, a))
    print('chart %d on %s = 0: h_1 = %s, q_1 = %s, q = %s' % (i, cond, r(hl[0]), r(ql[0]), [r(x) for x in ql]))
