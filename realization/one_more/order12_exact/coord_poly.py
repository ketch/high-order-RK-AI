"""python3 coord_poly.py OUT_FILE: for the genuine solutions (as in analyze_mid.py) of an msolve output of the middle
system modulo p, the polynomial over F_p whose roots are the distinct values of each coordinate, with the degrees of
its irreducible factors."""
import sys
from fractions import Fraction as Fr
import flint
import msparse, exact_halves as H, fields
from point1 import left_x, full_point, middle_residuals
P = msparse.parse(sys.argv[1]); p = P['p']
e = flint.nmod_poly(P['elim'], p); den = flint.nmod_poly(P['den'], p)
H.set_field(fields.fq_conv)
X11 = Fr(2, 5)
def minpoly(x, k):
    """minimal polynomial over F_p of x in F_(p^k) via the Frobenius orbit"""
    orb = [x]
    y = x
    for j in range(1, k):
        y = y**p if False else fields.FQ(y.v.pow_mod(p, fields.FQ.m))
        if y == x: break
        orb.append(y)
    # product of (X - y) over the orbit, coefficients in F_p
    poly = [fields.FQ.const(1)]
    for y in orb:
        new = [fields.FQ.const(0)]*(len(poly)+1)
        for i, c in enumerate(poly):
            new[i+1] = new[i+1]+c; new[i] = new[i]-c*y
        poly = new
    co = []
    for c in poly:
        assert c.v.degree() <= 0
        co.append(int(c.v.coeffs()[0]) if c.v.degree() == 0 else 0)
    return flint.nmod_poly(co, p)
acc = {nm: [] for nm in ('v6', 'v8', 'a', 'v10', 'd')}
ngen = 0
for g, mult in e.factor()[1]:
    fields.FQ.m = g; T = fields.FQ(flint.nmod_poly([0, 1], p)); dv = fields.FQ(den); vals = {}
    for k, v in enumerate(P['vars'][:-1]): vals[v] = -fields.FQ(flint.nmod_poly(P['params'][k], p))/dv
    r = T
    for c, v in zip(P['lin'][:-1], P['vars'][:-1]): r = r-vals[v]*c
    vals[P['vars'][-1]] = r/P['lin'][-1]
    try:
        if 'd' not in vals:
            a_, x6, x8, x9, x10 = left_x(vals['v6'], vals['v8'], vals['a'], vals['v10'])
            F = H.left_functionals(a_, x6, x8, x9, x10, H.Q(0)); JF = H.J(F['f5'])
            lam = [H.pair([H.Q(0)]*k+[H.Q(1)], JF) for k in range(6)]; vals['d'] = 2*lam[3]/(3*lam[2])
        X = full_point(vals['v6'], vals['v8'], vals['a'], vals['v10'], vals['d'], H.Q(X11))
        R = H.right_half(H.Q(Fr(7, 5)), H.Q(Fr(2, 3)), H.Q(Fr(4, 5)), X)
    except ZeroDivisionError: continue
    ngen += g.degree()
    for nm in acc: acc[nm].append(minpoly(vals[nm], g.degree()))
print('prime', p, 'genuine solutions', ngen)
for nm, L in acc.items():
    seen = {}
    for m in L: seen[str(m)] = m
    prod = flint.nmod_poly([1], p)
    for m in seen.values(): prod = prod*m
    degs = sorted(m.degree() for m in seen.values())
    print('  %-4s: %3d distinct values; minimal polynomials of degrees %s' % (nm, prod.degree(), degs))
