"""Positive control for claim 2 on I-alpha (check B): at random fixed scales c0 modulo a prime,
count the plane intersection points of the two scale equations and those on the source curve C.

Expect: total isolated intersections <= rv + su = 34 (Bezout on P^1 x P^1); the points on C number
deg c = 18 (FINDINGS 236, exact) for generic c0.  C is read from the data file bb/ia.json
(variables a = D, b = T); P, Q are our own (sources.py).
"""
import json
import random
import sympy as sp
from sources import D, T, c, ialpha, primitive_in_c

p = 1000003
ROOT = '../../../../cgpt/order14-24/bb/ia.json'
Cexpr = sp.sympify(json.load(open(ROOT))['curve'].replace('^', '**'),
                   locals={'a': D, 'b': T})
r = ialpha()
Pp, _ = primitive_in_c(r['P'], (D, T))
Qp, _ = primitive_in_c(r['Q'], (D, T))
CP = sp.Poly(Cexpr, T, D, modulus=p)
print('C bidegree (D, T):', sp.Poly(Cexpr, D).degree(), sp.Poly(Cexpr, T).degree())
random.seed(20261214)
for trial in range(3):
    c0 = random.randrange(2, p)
    Pc = sp.Poly(Pp.as_expr().subs(c, c0), T, D, modulus=p)
    Qc = sp.Poly(Qp.as_expr().subs(c, c0), T, D, modulus=p)
    R = sp.Poly(sp.resultant(Pc.as_expr(), Qc.as_expr(), T), D, modulus=p)
    RC = sp.Poly(sp.resultant(CP.as_expr(), Pc.as_expr(), T), D, modulus=p)
    RC2 = sp.Poly(sp.resultant(CP.as_expr(), Qc.as_expr(), T), D, modulus=p)
    g = sp.gcd(sp.gcd(R, RC), RC2)
    fl = R.factor_list()[1]
    print(f'c0={c0}: deg Res_T(P_c0, Q_c0) = {R.degree()} (bound 34); '
          f'factor degrees/multiplicities {sorted((f.degree(), m) for f, m in fl)}; '
          f'deg gcd with C-resultants = {g.degree()}; squarefree part of gcd: '
          f'{sp.Poly(sp.quo(g, sp.gcd(g, g.diff(D))), D, modulus=p).degree()}')
    lin = [(int((-f.all_coeffs()[1] * pow(int(f.all_coeffs()[0]), -1, p)) % p), m)
           for f, m in fl if f.degree() == 1]
    print('   linear factors: D =', lin, '(D=0 and D=1 are guards; 1/2 mod p =', pow(2, -1, p), ')')
    # moving points: roots of g's squarefree part off the fixed special D values
