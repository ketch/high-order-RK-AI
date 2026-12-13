"""Rank of the linear system Sigma in S (5 x 7 matrix over Q[G, c, Y, X]): where can it drop below 5?"""
import itertools, time
import sympy as sp
from lib import t, Ssym, G, c, Y, X, Jt, Sfun, Hfun
T0 = time.time()
e_poly = sp.expand((t - c) * (t - Y) * (t - X))
h = sp.expand(t * (t - c / 2) * e_poly)
forms = [Hfun(t ** (1 + i) * e_poly, Ssym) for i in range(3)] + [Sfun(Jt(Jt(h)), Ssym), Hfun(Jt(h), Ssym)]
Msig = sp.Matrix(5, 7, lambda i, j: sp.expand(forms[i]).coeff(Ssym[j]))
minors = []
for cols in itertools.combinations(range(7), 5):
    minors.append(sp.factor(Msig[:, list(cols)].det(method='berkowitz')))
g = 0
for mnr in minors:
    g = sp.gcd(g, mnr)
print('[X] gcd of the 21 maximal minors of Sigma (in G, c, Y, X):', sp.factor(g))
for mnr in minors[:3]:
    print('    sample minor:', mnr)
open('logs/sigma_minors.txt', 'w').write('\n'.join(str(z) for z in minors))
print('time %.1f s' % (time.time() - T0))
