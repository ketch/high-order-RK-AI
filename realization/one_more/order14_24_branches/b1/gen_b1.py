"""Branch 1 (A1, one endpoint): write the polynomials of the remaining finite system.
Built with ChatGPT's own routines (copies in ../cgpt_copy, from cgpt/order14-24/ii_shape.py,
endpoint_opening.py, endpoint_pair.py).  Variables: b (shape), k (here: the left opening node c,
in units of the nonzero central node), Y, X (opening nodes, same units).
Output (one polynomial per line, expanded, msolve/Singular syntax):
  W  = P21(b,c)    primitive degree-(21,21) factor of Res_Y(D,E)         README Sec. 8
  Ds = D(Y)        cubic with roots Y,X,G                                README Sec. 8 (II-beta F2)
  Es = E(Y)        stage-seven equation divided by Y c (Y-c)             README Sec. 8
  Xr = D_Y(X)      divided difference (D(X)-D(Y))/(X-Y)                  README Sec. 8
  V  = Delta       stage-nine determinant A(F)H(v)-A(v)H(F)              README Sec. 8
  P1 = P_1(b,kc)   middle-moment curve, kc = physical central node      README Sec. 8 (endpoint_opening.curve(1))
"""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'cgpt_copy'))
import sympy as S
from ii_shape import initial, determinant_data
from endpoint_opening import curve, b, k, t
W, Ds, Xrel, V = determinant_data()
f, j, D, E, R = initial()
X, Y = S.symbols('X Y')
Es = S.Poly(E.subs(t, Y), X, Y, k, b, domain=S.QQ).clear_denoms(convert=True)[1].primitive()[1].as_expr()
kc = S.Symbol('kc')
P1 = curve(1).subs(k, kc)
out = sys.argv[1]
with open(out, 'w') as fh:
    for name, p in (('W', W), ('Ds', Ds), ('Es', Es), ('Xr', Xrel), ('V', V), ('P1', P1)):
        p = S.expand(p.subs(k, S.Symbol('c')))
        s = str(p).replace('**', '^')
        assert '(' not in s and '/' not in s
        fh.write(name + ' ' + s + '\n')
        print(name, S.Poly(p).gens, S.Poly(p).degree_list(), len(S.Poly(p).terms()), flush=True)
