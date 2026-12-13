"""Singular script: local multiplicity of the central fibre at each of the ten constant-section
points, over Q(w) with w transcendental (generic multiplicity), and at w = 2 over Q.
Local coordinates: the free coefficients of f and g (one coefficient of each fixed to its value)."""
import sympy as sp
from forms import *
from cuts import central_matrices, constant_sections, fv, gv
Ms = central_matrices()
x = sp.symbols('x1:5'); y = sp.symbols('y1:5')
lines = []
for field, tag in [('(0,w)', 'generic'), ('0', 'w2')]:
    for side, j, fc, gc in constant_sections():
        fc = [sp.nsimplify(c) for c in fc]; gc = [sp.nsimplify(c) for c in gc]
        if side == 'L':
            gc = [c / gc[0] for c in gc]
        else:
            fc = [c / fc[0] for c in fc]
        # fix the coordinate equal to 1: f_j (L) or f_1 (R); g_1 (L) or g_j (R)
        fi = j - 1 if side == 'L' else 0
        gi = 0 if side == 'L' else j - 1
        F = list(fc); G = list(gc); xi = iter(x); yi = iter(y)
        for i in range(5):
            if i != fi: F[i] = F[i] + next(xi)
            if i != gi: G[i] = G[i] + next(yi)
        eqs = []
        for Mk in Ms:
            e = sp.expand((sp.Matrix([F]) * Mk * sp.Matrix(G))[0])
            if tag == 'w2': e = sp.expand(e.subs(w, 2))
            e = sp.together(e); e = sp.fraction(e)[0]
            eqs.append(str(sp.expand(e)).replace('**', '^'))
        lines.append(f'ring r_{tag}_{side}{j} = {field},(x1,x2,x3,x4,y1,y2,y3,y4),ds;')
        lines.append(f'ideal I = ' + ',\n'.join(eqs) + ';')
        lines.append(f'ideal S = std(I); print("{tag} {side}{j} local multiplicity " + string(vdim(S)));')
        lines.append('kill r_' + f'{tag}_{side}{j};')
lines.append('quit;')
open('localmult.sing', 'w').write('\n'.join(lines) + '\n')
