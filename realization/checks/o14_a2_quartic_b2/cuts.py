"""The left and right quartic cuts Q_L(f,g,w), Q_R(f,g,w) = Q_L(g,f,1-w) as polynomials
in f1..f5, g1..g5, w, and the ten constant sections of the central pencil."""
import sympy as sp
from forms import *

fv = sp.symbols('f1:6'); gv = sp.symbols('g1:6')

def QL_expr(fc, gc, ww):
    g = {j + 1: gc[j] for j in range(5)}
    S = lambda h: B(h, pmul(lin(1 - ww), g))
    m = [S(J(J({i + 1: sp.Integer(1)}))) for i in range(5)]
    a = list(fc)
    a4 = a[4]
    b = -sum(a[i] * m[i + 1] for i in range(4))
    d = -a4 * sum(a[i] * m[i + 2] for i in range(3)) - a[3] * b
    M = sp.Matrix([[m[0], m[1], m[2], a4 * m[3]],
                   [m[1], m[2], m[3], a4 * m[4]],
                   [m[2], m[3], m[4], b],
                   [a4 * m[3], a4 * m[4], b, d]])
    return sp.expand(M.det(method='berkowitz'))

QL = QL_expr(fv, gv, w)
QR = sp.expand(QL.subs({**{fv[i]: gv[i] for i in range(5)}, **{gv[i]: fv[i] for i in range(5)}, w: 1 - w}, simultaneous=True))

def central_matrices():
    f = {i + 1: fv[i] for i in range(5)}; g = {j + 1: gv[j] for j in range(5)}
    C = central_forms(f, g)
    return [sp.Matrix(5, 5, lambda i, j: sp.Poly(F, *fv, *gv).coeff_monomial(fv[i] * gv[j])) for F in C]

def constant_sections():
    """Partners: for f = t^j the g with all eight forms zero for every w, and reflected."""
    Ms = central_matrices()
    out = []
    for j in range(1, 6):
        e = sp.zeros(5, 1); e[j - 1] = 1
        rows = sp.Matrix.vstack(*[(e.T * Mk) for Mk in Ms])         # 8 x 5 in g, entries in Q[w]
        rows = rows.applyfunc(sp.expand)
        Pw = sp.Matrix([[sp.Poly(x, w).coeff_monomial(w**k) for x in rows.row(i)] for i in range(8) for k in range(3)])
        ns = Pw.nullspace()
        assert len(ns) == 1, (j, len(ns))
        out.append(('L', j, [0] * (j - 1) + [1] + [0] * (5 - j), list(ns[0])))
        rows = sp.Matrix.hstack(*[(Mk * e) for Mk in Ms]).T.applyfunc(sp.expand)   # 8 x 5 in f
        Pw = sp.Matrix([[sp.Poly(x, w).coeff_monomial(w**k) for x in rows.row(i)] for i in range(8) for k in range(3)])
        ns = Pw.nullspace()
        assert len(ns) == 1, (j, len(ns))
        out.append(('R', j, list(ns[0]), [0] * (j - 1) + [1] + [0] * (5 - j)))
    return out

if __name__ == '__main__':
    print('Q_L terms', len(sp.Poly(QL, *fv, *gv, w).terms()), 'degrees f,g,w',
          sp.Poly(QL, *fv).total_degree(), sp.Poly(QL, *gv).total_degree(), sp.Poly(QL, w).degree())
    for side, j, fc, gc in constant_sections():
        fc = [sp.nsimplify(x) for x in fc]; gc = [sp.nsimplify(x) for x in gc]
        # normalize
        sc = [x for x in (gc if side == 'L' else fc) if x != 0][0]
        if side == 'L': gc = [x / sc for x in gc]
        else: fc = [x / sc for x in fc]
        vL = sp.factor(QL.subs(dict(zip(fv, fc))).subs(dict(zip(gv, gc))))
        vR = sp.factor(QR.subs(dict(zip(fv, fc))).subs(dict(zip(gv, gc))))
        print(side, j, 'f =', fc, 'g =', gc, '\n    Q_L =', vL, '   Q_R =', vR)
