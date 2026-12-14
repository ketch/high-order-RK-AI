import json, os
import sympy as sp
from sources import derive, ROOT, c, D, T
d = derive('Ia')
js = json.load(open(os.path.join(ROOT, 'cgpt', 'order14-24', 'bb', 'ia.json')))
A_, B_ = sp.symbols('a b')
def par(e): return sp.sympify(e.replace('^', '**')).subs({A_: D, B_: T}, simultaneous=True)
sc = [sum(par(e) * c**k for k, e in enumerate(lst)) for lst in js['scale_polynomials_ascending']]
P, Q = d['P'].as_expr(), d['Q'].as_expr()
al, b0, b1 = sp.symbols('al b0 b1')
expr = sp.expand(sc[1] - al * Q - (b0 + b1 * c) * P)
eqs = sp.Poly(expr, c).all_coeffs()
sol = sp.solve(eqs, [al, b0, b1], dict=True)
print('json Q = al*Q_own + (b0+b1 c) P :', [{k: sp.factor(v) for k, v in s_.items()} for s_ in sol])
