"""Write a Singular script eliminating (G, c) from the three forms P_G(c), D - cE, U - cV on the line
S = S0 + l S1 of i_lines.py (seed SEED): its eliminant should vanish exactly at the roots of J4 * I on the line.
usage: python3 forms_elim.py SEED CHAR > file.sing"""
import random, sys
import sympy as sp
from lib import G, c, DEUV
seed, char = int(sys.argv[1]), int(sys.argv[2])
r = random.Random(seed)
S0 = [r.randrange(1, 110) for _ in range(7)]
S1 = [r.randrange(1, 110) for _ in range(7)]
l = sp.Symbol('l')
Sl = [a + l * b for a, b in zip(S0, S1)]
(D, E, U, V), p = DEUV(Sl)
eqs = [sum(p[j] * c ** j for j in range(4)), D - c * E, U - c * V]
out = []
for e in eqs:
    P = sp.Poly(sp.expand(e), G, c, l)
    den = sp.lcm([sp.denom(co) for co in P.coeffs()])
    out.append(str(sp.expand(e * den)).replace('**', '^'))
print('ring r=%d,(G,c,l),(dp(2),dp(1));' % char)
print('option(redSB);')
print('ideal I=' + ',\n'.join(out) + ';')
print('ideal E=eliminate(I,G*c);')
print('"eliminant:"; E;')
print('quit;')
