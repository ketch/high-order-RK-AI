"""python3 analyze_mid.py OUT_FILE [X11]: for each irreducible factor g of the eliminating polynomial of an msolve
output (prime field p), work in F_p[T]/(g) (a finite field containing the corresponding points), check the middle
equations, and test nondegeneracy: the left and right halves and the full step-1 point (with x11 = X11, default 2/5)
can be built without division by zero, the nodes are distinct where they must be, and lam2, lam3 != 0."""
import sys
from fractions import Fraction as Fr
import flint
import msparse, exact_halves as H, fields
from point1 import middle_residuals, full_point, left_x
P = msparse.parse(sys.argv[1]); p = P['p']; X11 = Fr(sys.argv[2]) if len(sys.argv) > 2 else Fr(2, 5)
print('prime', p, 'variables', P['vars'], 'degree', P['deg'])
e = flint.nmod_poly(P['elim'], p); den = flint.nmod_poly(P['den'], p)
H.set_field(fields.fq_conv)
summary = {}
for g, mult in e.factor()[1]:
    fields.FQ.m = g
    T = fields.FQ(flint.nmod_poly([0, 1], p))
    dv = fields.FQ(den)
    vals = {}
    for k, v in enumerate(P['vars'][:-1]): vals[v] = -fields.FQ(flint.nmod_poly(P['params'][k], p))/dv
    r = T
    for c, v in zip(P['lin'][:-1], P['vars'][:-1]): r = r-vals[v]*c
    vals[P['vars'][-1]] = r/P['lin'][-1]
    v6, v8, a, v10 = vals['v6'], vals['v8'], vals['a'], vals['v10']
    status = []; stage = ['start']
    try:
        if 'd' in vals: d = vals['d']
        else:
            # d = 2 lam3/(3 lam2)
            stage[0] = 'left_functionals'; a_, x6, x8, x9, x10 = left_x(v6, v8, a, v10)
            F = H.left_functionals(a_, x6, x8, x9, x10, H.Q(0)); JF = H.J(F['f5'])
            lam = [H.pair([H.Q(0)]*k+[H.Q(1)], JF) for k in range(6)]
            stage[0] = 'd'; d = 2*lam[3]/(3*lam[2])
        stage[0] = 'middle'; res = middle_residuals(v6, v8, a, v10, d)
        if not all(x == 0 for x in res): status.append('middle eqs FAIL')
        a_, x6, x8, x9, x10 = left_x(v6, v8, a, v10)
        nodes = {'0': H.Q(0), 'a/2': a/2, 'a': a, 'x6': x6, 'x8': x8, 'x9': x9, 'x10': x10}
        names = list(nodes)
        eq = [(u, w) for i, u in enumerate(names) for w in names[i+1:] if nodes[u] == nodes[w]]
        if eq: status.append('equal nodes %s' % eq)
        stage[0] = 'full_point'; X = full_point(v6, v8, a, v10, d, H.Q(X11))
        stage[0] = 'left_half'; L = H.left_half(a/3, X, H.Q(X11))
        stage[0] = 'right_half'; R = H.right_half(H.Q(Fr(7, 5)), H.Q(Fr(2, 3)), H.Q(Fr(4, 5)), X)
        stage[0] = 'join'; S = H.join(L, R)
        lin = H.linear_system(X, H.Q(X11))
        if not all(x == 0 for x in lin): status.append('linear system FAIL')
        rn = [1-h for h in R.c]
        if any(c == r_ for c in L.c for r_ in rn): status.append('left node = right node')
    except (ZeroDivisionError, AssertionError) as ex:
        status.append('degenerate in %s: %s' % (stage[0], ex))
    key = ', '.join(status) if status else 'ok'
    summary.setdefault(key, []).append(g.degree())
    print('factor degree %3d mult %d: %s' % (g.degree(), mult, key), flush=True)
print('summary:', {k: (sum(v), sorted(v)) for k, v in summary.items()})
