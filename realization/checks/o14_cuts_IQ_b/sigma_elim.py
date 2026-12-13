"""Write a Singular script: eliminate the nodes from Sigma restricted to the line S = S0 + l S1 of
i_lines.py (seed SEED).  Nodes: G, c, and s = Y + X, pp = Y X (so e(t) = (t - c)(t^2 - s t + pp)); c != 0 via u c = 1.
usage: python3 sigma_elim.py SEED CHAR > file.sing"""
import random, sys
import sympy as sp
from lib import t, Ssym, Jt, Sfun, Hfun
seed, char = int(sys.argv[1]), int(sys.argv[2])
r = random.Random(seed)
S0 = [r.randrange(1, 110) for _ in range(7)]
S1 = [r.randrange(1, 110) for _ in range(7)]
G, c, s, pp, l, u = sp.symbols('G c s pp l u')
e_poly = sp.expand((t - c) * (t ** 2 - s * t + pp))
h = sp.expand(t * (t - c / 2) * e_poly)
Sl = [a + l * b for a, b in zip(S0, S1)]
eqs = [Hfun(t ** (1 + i) * e_poly, Sl, G) for i in range(3)] + [Sfun(Jt(Jt(h)), Sl), Hfun(Jt(h), Sl, G), u * c - 1]
eqs = [sp.Poly(sp.expand(e), G, c, s, pp, u, l) for e in eqs]
eqs = [str(sp.expand(e.as_expr() / e.content() if False else e.as_expr() * sp.lcm([sp.denom(co) for co in e.coeffs()]))).replace('**', '^') for e in eqs]
print('ring r=%d,(G,c,s,pp,u,l),(dp(5),dp(1));' % char)
print('option(redSB);')
print('ideal I=' + ',\n'.join(eqs) + ';')
print('ideal E=eliminate(I,G*c*s*pp*u);')
print('"eliminant:"; E;')
print('quit;')
