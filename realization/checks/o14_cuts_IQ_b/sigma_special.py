"""Rank of Sigma (5 x 7) on special node relations, at random rational values of the remaining nodes (c = 1)."""
import random
import sympy as sp
from lib import t, Ssym, Jt, Sfun, Hfun
G, Y, X = sp.symbols('G Y X')
def sig(Gv, cv, Yv, Xv):
    e_poly = sp.expand((t - cv) * (t - Yv) * (t - Xv))
    h = sp.expand(t * (t - sp.Rational(cv) / 2) * e_poly)
    f = [Hfun(t ** (1 + i) * e_poly, Ssym, Gv) for i in range(3)] + [Sfun(Jt(Jt(h)), Ssym), Hfun(Jt(h), Ssym, Gv)]
    return sp.Matrix(5, 7, lambda i, j: sp.expand(f[i]).coeff(Ssym[j]))
rnd = random.Random(5)
R = lambda: sp.Rational(rnd.randint(-50, 50), rnd.randint(1, 7))
cases = {'generic': {}, 'G=0': {G: 0}, 'G=1(=c)': {G: 1}, 'G=Y': {G: Y}, 'G=X': {G: X}, 'G=1/2': {G: sp.Rational(1, 2)},
         'Y=X': {Y: X}, 'X=1': {X: 1}, 'X=0': {X: 0}, 'Y=0': {Y: 0}, 'X=1/2': {X: sp.Rational(1, 2)},
         'G=X=0': {G: 0, X: 0}}
for name, sub in cases.items():
    ranks = set()
    for _ in range(3):
        vals = {G: R(), Y: R(), X: R()}
        full = {k: (sp.sympify(v).subs(vals) if k in sub else vals[k]) for k, v in vals.items()}
        for k, v in sub.items():
            full[k] = sp.sympify(v).subs(vals)
        ranks.add(sig(full[G], 1, full[Y], full[X]).rank())
    print('%-10s rank of Sigma at random remaining nodes: %s' % (name, sorted(ranks)))
