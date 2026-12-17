"""python3 small_factors.py OUT_FILE MAXDEG: for each irreducible factor g (degree <= MAXDEG) of the eliminating
polynomial of an msolve output of the middle system, the degree over F_p of each coordinate (v6, v8, a, v10, d) of the
corresponding points (the smallest j with x^(p^j) = x), and for degree-1 values a rational reconstruction."""
import sys
from fractions import Fraction as Fr
import flint
import msparse, exact_halves as H, fields
from point1 import left_x
P = msparse.parse(sys.argv[1]); p = P['p']; maxdeg = int(sys.argv[2])
e = flint.nmod_poly(P['elim'], p); den = flint.nmod_poly(P['den'], p)
H.set_field(fields.fq_conv)
def ratrec(x):
    x = int(x); r0, r1, s0, s1 = p, x, 0, 1
    while r1*r1*2 > p: q = r0//r1; r0, r1, s0, s1 = r1, r0-q*r1, s1, s0-q*s1
    return Fr(r1, s1) if s1 != 0 else None
def frob_degree(x, k):
    y = x
    for j in range(1, k+1):
        y = fields.FQ(y.v.pow_mod(p, fields.FQ.m)) if hasattr(y.v, 'pow_mod') else y**p
        if y == x: return j
    return None
for g, mult in e.factor()[1]:
    if g.degree() > maxdeg: continue
    fields.FQ.m = g; T = fields.FQ(flint.nmod_poly([0, 1], p)); dv = fields.FQ(den); vals = {}
    for k, v in enumerate(P['vars'][:-1]): vals[v] = -fields.FQ(flint.nmod_poly(P['params'][k], p))/dv
    r = T
    for c, v in zip(P['lin'][:-1], P['vars'][:-1]): r = r-vals[v]*c
    vals[P['vars'][-1]] = r/P['lin'][-1]
    if 'd' not in vals:
        a_, x6, x8, x9, x10 = left_x(vals['v6'], vals['v8'], vals['a'], vals['v10'])
        F = H.left_functionals(a_, x6, x8, x9, x10, H.Q(0)); JF = H.J(F['f5'])
        lam = [H.pair([H.Q(0)]*k+[H.Q(1)], JF) for k in range(6)]; vals['d'] = 2*lam[3]/(3*lam[2])
    out = []
    for nm in ('v6', 'v8', 'a', 'v10', 'd'):
        x = vals[nm]; k = frob_degree(x, g.degree())
        s = '%s: deg %s' % (nm, k)
        if k == 1: s += ' (= %s mod p)' % ratrec(x.v.coeffs()[0] if x.v.degree() >= 0 else 0)
        out.append(s)
    print('factor degree', g.degree(), '|', '; '.join(out), flush=True)
