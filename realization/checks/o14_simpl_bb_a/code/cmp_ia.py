"""Compare own I-alpha scale equations with the data in cgpt/.../bb/ia.json (data only)."""
import json, os
import sympy as sp
from sources import derive, ROOT, c, D, T
d = derive('Ia')
js = json.load(open(os.path.join(ROOT, 'cgpt', 'order14-24', 'bb', 'ia.json')))
A_, B_ = sp.symbols('a b')
def par(e): return sp.sympify(e.replace('^', '**')).subs({A_: D, B_: T}, simultaneous=True)
sc = [sum(par(e) * c**k for k, e in enumerate(lst)) for lst in js['scale_polynomials_ascending']]
P, Q = d['P'].as_expr(), d['Q'].as_expr()
print('own P :', sp.factor(sp.Poly(P, c).LC()), '| content removed:', sp.factor(d['contP'].as_expr()))
print('own Q content removed:', sp.factor(d['contQ'].as_expr()))
print('ratio json0/P =', sp.cancel(sc[0] / P))
r = sp.cancel(sc[1] / Q)
print('ratio json1/Q =', sp.factor(r))
for k, poly in enumerate(sc):
    pp = sp.Poly(poly, D, T)
    print('json scale poly', k, 'deg_c', sp.Poly(poly, c).degree(), 'bidegree', pp.degree(D), pp.degree(T))
print('own moments n1..n6 (D,T):', d['mom'])
jm = [sp.cancel(par(nu) / par(de)) for nu, de in js['normalized_moments_n0_to_n6']]
print('json moments n1..n6 agree:', all(sp.cancel(jm[j + 1] - d['mom'][j]) == 0 for j in range(6)))
print('own s, beta:', sp.factor(d['sol'][sp.Symbol('s')]), sp.factor(d['sol'][sp.Symbol('beta')]))
