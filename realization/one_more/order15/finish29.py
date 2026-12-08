"""finish29.py FILE_WITH_NL_LINE LINE OUT [DIGITS] [r3 r5]: refine (10 equations), solve zeta n^2 = 0 for c_6, write the tableau."""
import sys, json, numpy as np
import core, tab29, lin29, nl29, mpref
from mpmath import mp, mpf, findroot
fn, ln, out = sys.argv[1], int(sys.argv[2]), sys.argv[3]; dig = int(sys.argv[4]) if len(sys.argv) > 4 else 110; l = open(fn).read().splitlines()[ln]; v = np.array(json.loads(l[l.index('['):]))
nl29.SC[0] = nl29.scale(v); g = nl29.G(v); M = lin29.jac(nl29.G, v, g); print('start', np.abs(g).max(), 'singular values', np.linalg.svd(M/np.abs(M).max(1)[:, None])[1])
Y = float(v[1]); r3, r5 = (map(float, sys.argv[5:7]) if len(sys.argv) > 6 else (None, None))
def zn2(h, Fv):
    F = core.left_fun(Fv); L = tab29.Half(); one = core.ONE; x, g = F['x'], F['g']; tab29.opening(L, x, h); c9 = x/(1-g); L.add(5, c9, core.lin((one, core.der(x, 1)), (g, core.der0(1)))); L.add(6, c9, F['ze'])
    n = [L.A[i][1] if i > 1 else 0*one for i in range(10)]; z = L.ann[-1][1]; s = sum((a*b*b for a, b in zip(z, n)), 0*one); return s, max(abs(a) for r in L.A for a in r), L
r = np.random.default_rng(0); best = None; np.seterr(all='ignore')
for k in range(400 if r3 is None else 1):                                     # opening with small coefficients
    a, b = r.uniform(.05, 1.1, 2) if r3 is None else (r3, r5); gr = np.linspace(.031, 1.21, 40); val = []
    for q in gr:
        try: val.append(zn2([a/2, a, b, q], list(v[:8]))[0])
        except ZeroDivisionError: val.append(np.nan)
    for i in range(39):
        if val[i]*val[i+1] < 0 and abs(val[i])+abs(val[i+1]) < 1e3:
            lo, hi, fl = gr[i], gr[i+1], val[i]
            for _ in range(45):
                m = (lo+hi)/2; f = zn2([a/2, a, b, m], list(v[:8]))[0]
                if f*fl > 0: lo = m
                else: hi = m
            f, m, _ = zn2([a/2, a, b, lo], list(v[:8]))
            if abs(f) < 1e-6 and (best is None or m < best[0]): best = (m, a, b, lo)
print('opening: max a, c3/x, c5/x, c6/x', best)
mp.dps = dig+40; core.set_one(mpf(1)); tab29.TOL[0] = mpf(10)**-20
def F(y): E, te, d = nl29.full(y); return list(E)+[sum(t) for t in te]
z, n = mpref.refine(F, [float(a) for a in v], M); a, b = mpf(best[1]), mpf(best[2]); q = mpf(best[3])
for _ in range(12):
    h = mpf(10)**(-mp.dps//3); s = lambda q: zn2([a/2, a, b, q], z[:8])[0]; f = s(q); d = f*2*h/(s(q+h)-s(q-h)); q -= d
    if abs(d) < mpf(10)**(-mp.dps+15): break
core.CONS.clear(); F0, L, R, T = tab29.build(z, [a/2, a, b, q], z[14:19], z[19]); A, bb, c = mpref.report(L, R, T)
for i in range(29):                                                           # weights and entries that vanish by the theory
    if i in (1, 2, 3, 4, 5, 6, 8, 9): assert abs(bb[i]) < mpf(10)**(-dig-5); bb[i] = mpf(0)
mpref.write(out, A, bb, ['explicit Runge-Kutta method, 29 stages, order 15 (all rooted trees), numerical', 'unknowns x Y w3 w4 a4 w5 a5 b5 C p3 p4 p5 e ka r2 r3 h6 h9 h11 th = '+' '.join(mp.nstr(t, dig) for t in z), 'opening c2/x c3/x c5/x c6/x = '+' '.join(mp.nstr(t, dig) for t in (a/2, a, b, q))], dig)
