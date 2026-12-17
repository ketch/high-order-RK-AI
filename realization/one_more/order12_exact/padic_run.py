"""Driver: lift the F_p-rational genuine solutions of an msolve output of the middle system (5-variable form with d,
or the d-eliminated form) and test whether the distinct v6-values among them form Galois orbits of small size."""
import sys, itertools, time
from fractions import Fraction as Fr
import flint
from padic import *
p = int(sys.argv[1]); out = sys.argv[2]; nsteps = int(sys.argv[3])
T0 = time.time()
S = system(); ST = [intpoly(e) for e in S]
DT = [[dterms(t, i) for i in range(5)] for t in ST]
print('system ready', time.time()-T0, flush=True)
P = msparse.parse(out); assert P['p'] == p
H.set_field(fields.nmod_conv(p))
pts = []
for pt in msparse.fp_points(P):
    v6_, v8_, a_, v10_ = pt['v6'], pt['v8'], pt['a'], pt['v10']
    try:
        if 'd' in pt: d_ = pt['d']
        else:
            A_, x6, x8, x9, x10 = left_x(v6_, v8_, a_, v10_)
            F = H.left_functionals(A_, x6, x8, x9, x10, H.Q(0)); JF = H.J(F['f5'])
            lam = [H.pair([H.Q(0)]*k+[H.Q(1)], JF) for k in range(6)]; d_ = 2*lam[3]/(3*lam[2])
        X = full_point(v6_, v8_, a_, v10_, d_, H.Q(Fr(2, 5)))
        R = H.right_half(H.Q(Fr(7, 5)), H.Q(Fr(2, 3)), H.Q(Fr(4, 5)), X)
    except ZeroDivisionError: continue
    pts.append([int(v6_), int(v8_), int(a_), int(v10_), int(d_)])
print(len(pts), 'genuine F_p-rational solutions', flush=True)
lifted = []
for x in pts:
    assert all(ev(t, x, p) == 0 for t in ST), 'not a solution mod p'
    xl, m = lift(ST, DT, x, p, nsteps); lifted.append(xl)
print('lifted to p^%d' % (2**nsteps), time.time()-T0, flush=True)
v6s = sorted({x[0] for x in lifted})
print('distinct v6 values:', len(v6s))
for r in range(1, len(v6s)+1):
    for sub in itertools.combinations(v6s, r):
        # elementary symmetric functions
        e = [1]
        for v in sub:
            e = [((e[i] if i < len(e) else 0)-(v*e[i-1] if i > 0 else 0)) % m for i in range(len(e)+1)]
        recs = [ratrec(c, m) for c in e[1:]]
        ok = all(rr is not None for rr in recs)
        if ok:
            print('subset size %d: symmetric functions reconstruct:' % r, [str(rr) for rr in recs][:3], '... max digits', max(len(str(rr)) for rr in recs))
        else:
            print('subset size %d: no reconstruction' % r)
