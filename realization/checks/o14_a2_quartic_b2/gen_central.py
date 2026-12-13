"""Write central.json: the eight central forms as 5x5 matrices C_k(w) = sum_e C_k[e] w^e
(rows f_1..f_5, columns g_1..g_5), each form scaled to a primitive integer form; the moment
coefficients m_i = sum_j (mc[i][j][0] + mc[i][j][1] w) g_j (rational, as strings); the ten
constant sections; and the charts.  All from forms.py / cuts.py (independent of cgpt code)."""
import json
import sympy as sp
from forms import *
from cuts import central_matrices, constant_sections, fv, gv

Ms = central_matrices()
out = {'forms': []}
for Mk in Ms:
    den = sp.ilcm(*[sp.fraction(sp.Poly(x, w).coeffs()[i])[1] for x in Mk if x != 0 for i in range(len(sp.Poly(x, w).coeffs()))])
    Mi = (Mk * den).applyfunc(sp.expand)
    cont = sp.igcd(*[int(c) for x in Mi if x != 0 for c in sp.Poly(x, w).coeffs()])
    Mi = (Mi / cont).applyfunc(sp.expand)
    out['forms'].append([[[int(sp.Poly(Mi[i, j], w).coeff_monomial(w**e)) for e in range(3)] for j in range(5)] for i in range(5)])
# moments m_i = S(J^2 t^(i+1)), S(h) = B(h, (s-(1-w)) g)
g = {j + 1: gv[j] for j in range(5)}
mc = []
for i in range(5):
    mi = sp.expand(B(J(J({i + 1: sp.Integer(1)})), pmul(lin(1 - w), g)))
    mc.append([[str(sp.Poly(mi, gv[j], w).coeff_monomial(gv[j] * w**e)) for e in range(2)] for j in range(5)])
out['moments'] = mc
cs = []
for side, j, fc, gc in constant_sections():
    fc = [sp.nsimplify(x) for x in fc]; gc = [sp.nsimplify(x) for x in gc]
    cs.append({'side': side, 'j': j, 'f': [str(x) for x in fc], 'g': [str(x) for x in gc]})
out['constant_sections'] = cs
out['charts'] = {'h': [2, -3, 5, 1, 4], 'k': [3, 1, -2, 5, -1], 'y': [1, -1, 2, 3, -5], 'z': [4, 2, 1, -3, 2]}
json.dump(out, open('central.json', 'w'), indent=0)
print('ok')
