"""The generic identity Res_G(F, B) = kappa * R * Res_G(D, E)^3 behind I (end_checks/README.md, "To verify the first
division"), on a random rational line in the 34-dimensional space of coefficients of
  P(G, c) (bidegree (3,3)), D, E (degree 3 in G), U, V (degree 4 in G),
with F = DV - EU (prescribed degree 7), B = sum_i P_i(G) D^i E^(3-i) (prescribed degree 12), where
P(G, c) = sum_i P_i(G) c^i.  R = the resultant of the three forms P(G,c), D - cE, U - cV on P^1 x P^1 (degree 34 on a
line); here its zero set on the line is computed independently by eliminating (G, c) with Singular over Q.
usage: python3 gen_coeff.py SEED   -> writes logs/gen_coeff_SEED.json and gen_coeff_SEED.sing
"""
import json
import random
import sys
from fractions import Fraction
import sympy as sp
from lib import sylvester_det, interpolate, pdivmod, pmul, ppow, deg, peval

seed = int(sys.argv[1])
r = random.Random(seed)
rv = lambda: (r.randint(-20, 20), r.randint(-20, 20))
Pc = {(i, j): rv() for i in range(4) for j in range(4)}
Dc, Ec = [rv() for _ in range(4)], [rv() for _ in range(4)]
Uc, Vc = [rv() for _ in range(5)], [rv() for _ in range(5)]


def at(pair, x):
    return Fraction(pair[0]) + x * pair[1]


def polys_at(x):
    D = [at(z, x) for z in Dc]
    E = [at(z, x) for z in Ec]
    U = [at(z, x) for z in Uc]
    V = [at(z, x) for z in Vc]
    Pi = [[at(Pc[(i, j)], x) for i in range(4)] for j in range(4)]       # Pi[j] = coefficient of c^j, poly in G
    F = [a - b for a, b in zip(pmul(D, V) + [0], pmul(E, U) + [0])][:8]
    Bp = [Fraction(0)] * 13
    for j in range(4):
        term = pmul(pmul(Pi[j], ppow(D, j)), ppow(E, 3 - j))
        for k, z in enumerate(term):
            Bp[k] += z
    pad = lambda a, n: (list(a) + [Fraction(0)] * (n + 1))[:n + 1]
    return pad(F, 7), pad(Bp, 12), pad(D, 3), pad(E, 3)


xs = list(range(-30, 30))
vals = []
for x in xs:
    F, B, D, E = polys_at(Fraction(x))
    vals.append((sylvester_det(F, B, 7, 12), sylvester_det(D, E, 3, 3)))
RFB = interpolate(xs[:53], [v[0] for v in vals[:53]])
RDE = interpolate(xs[:7], [v[1] for v in vals[:7]])
assert all(peval(RFB, x) == v[0] for x, v in zip(xs[53:], vals[53:]))
assert all(peval(RDE, x) == v[1] for x, v in zip(xs[7:], vals[7:]))
Q, rem = pdivmod(RFB, ppow(RDE, 3))
print('[X] seed %d: deg Res(F,B) = %d, deg Res(D,E) = %d, Res(D,E)^3 divides Res(F,B): %s, quotient degree %d'
      % (seed, deg(RFB), deg(RDE), not any(rem), deg(Q)))
json.dump(dict(Q=[str(z) for z in Q]), open('logs/gen_coeff_%d.json' % seed, 'w'))
G, c, l = sp.symbols('G c l')
lin = lambda z: z[0] + z[1] * l
eqs = [sum(lin(Pc[(i, j)]) * G ** i * c ** j for i in range(4) for j in range(4)),
       sum(lin(Dc[i]) * G ** i for i in range(4)) - c * sum(lin(Ec[i]) * G ** i for i in range(4)),
       sum(lin(Uc[i]) * G ** i for i in range(5)) - c * sum(lin(Vc[i]) * G ** i for i in range(5))]
with open('gen_coeff_%d.sing' % seed, 'w') as fh:
    fh.write('ring r=0,(G,c,l),(dp(2),dp(1));\noption(redSB);\nideal I=%s;\nideal E=eliminate(I,G*c);\n'
             '"eliminant:"; E;\nquit;\n' % ',\n'.join(str(sp.expand(e)).replace('**', '^') for e in eqs))
