"""Exact tests at rational base points left by the parametrizations (content zeros, points at a(a+1) = 0):
all flag pairs, the shape from a nonzero pair, its exact rank, f_1, f_5."""
import sympy as sp
from a2lib import *
lam = sp.symbols('lam')
a_, b_ = sp.symbols('a b')
pts = [(0, 'F2', -1, 0), (1, 'F4', sp.Rational(-1, 2), None), (2, 'F4', sp.Rational(-1, 3), None)]
curves = {(1, 'F4'): 8*a_**3*b_ - 11*a_**2*b_ - a_**2 + 2*a_ - 1,
          (2, 'F4'): 36*a_**7-144*a_**6+195*a_**5-72*a_**4-51*a_**3+6*a_**2*b_+39*a_**2-10*a_*b_+3*b_-3}
for i, flag, av, bv in pts:
    if bv is None:
        bv = sp.solve(curves[(i, flag)].subs(a_, av), b_)[0]
    rows, hl, ql, g = chart(i)
    sub = {a: av, b: bv}
    hv = [sp.nsimplify(sp.sympify(x).subs(sub)) for x in hl]; qv = [sp.nsimplify(sp.sympify(x).subs(sub)) for x in ql]
    h, q = poly(hv), poly(qv)
    f = h + lam * q
    if flag == 'F2':
        ms = minors(mat([h, q, t * h, t * q, J(f)], 6), 5)
    else:
        ms = minors(mat([h, q, t * sp.diff(f, t)], 5), 3)
    ms = [sp.expand(m) for m in ms]
    nz = [m for m in ms if m != 0]
    guards = [sp.sympify(x).subs(sub) for x in (g,)]
    if not nz:
        print('chart %d %s (a,b)=(%s,%s): all flag minors vanish (pencil)' % (i, flag, av, bv)); continue
    sols = sp.solve(nz[0], lam)
    ok = all(sp.simplify(m.subs(lam, sols[0])) == 0 for m in nz) if sols else None
    fs = sp.expand(f.subs(lam, sols[0])) if sols else sp.expand(q)
    M = signed_normal(Qcols(fs))
    print('chart %d %s (a,b)=(%s,%s): lambda=%s consistent %s, shape %s, rank six: %s, f_1=%s, f_5=%s, cofactor content %s' % (
        i, flag, av, bv, sols, ok, tolist(fs, t, 1, 5), any(x != 0 for x in M), fs.coeff(t, 1), fs.coeff(t, 5), guards))
