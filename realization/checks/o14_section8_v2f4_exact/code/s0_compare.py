"""Step 0: build the direct system from the README formulas (v2lib.py) and compare it, polynomial by
polynomial up to a nonzero rational factor, with the system of the earlier check
(realization/checks/o14_section8_b/v2chart_32003.sing, generated there by s4_v2chart.py).
Usage: python3 s0_compare.py PATH_TO_v2chart_32003.sing"""
import sys
import sympy as S
from v2lib import full_system, G, lam, X, Y, c, k, b

mine = full_system()
src = open(sys.argv[1]).read()
body = src.split('ideal I = ')[1].split(';')[0]
g2, g3, g4, g5 = G[1:]
loc = dict(g2=g2, g3=g3, g4=g4, g5=g5, lam=lam, X=X, Y=Y, c=c, k=k, b=b)
theirs = [S.sympify(x.replace('^', '**'), locals=loc) for x in body.split(',\n')]
assert len(mine) == len(theirs) == 13, (len(mine), len(theirs))
gens = (g2, g3, g4, g5, lam, X, Y, c, k, b)
for i, (p, q) in enumerate(zip(mine, theirs)):
    P = S.Poly(p, *gens)
    Q = S.Poly(q, *gens)
    # ratio must be a nonzero rational constant
    mon = P.monoms()[0]
    r = Q.coeff_monomial(mon) / P.coeff_monomial(mon)
    ok = r != 0 and (Q - P * r).is_zero
    print('equation %2d: equal up to the factor %s: %s' % (i + 1, r, ok))
    assert ok
print('[X] all 13 equations agree with the earlier check up to nonzero rational factors')
