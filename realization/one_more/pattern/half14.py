"""One half of order 14 alone: can the entry condition e = 0 hold (orders 1,2,3,4,4,5,5,6,6,7,7; U_6 of dimension 2, U_7 of dimension 5)?
For random c,x6,x7,x8,s8 scan x10 and look for sign changes of e that are zeros (not poles); report how far the solution is from degenerate.
python3 half14.py seed tries"""
import sys, numpy as np, join14np as Q
from scipy.optimize import brentq
rng = np.random.default_rng(int(sys.argv[1])); T = int(sys.argv[2])
for opt in (0, 1):
    found = 0; sgn = []; ex = []
    for k in range(T):
        th = np.concatenate([rng.uniform(.05, .95, 4), rng.uniform(0, 3.14, 1)])
        def e(x):
            o, v = Q.half(np.append(th, x), opt)
            # make the sign independent of the orientation of the two order-7 functionals and of the two order-6 ones where they enter
            F6 = np.array([g[:6] for q, g in o.F if q >= 6][:3]).T; sh = lambda g, y: -(g[1:]-y*g[:-1]); x10, x11 = o.nodes[6], o.nodes[7]
            a11 = np.linalg.lstsq(F6[:, :2], sh(o.F[-2][1], x11), rcond=None)[0]; a12 = np.linalg.lstsq(F6, sh(o.F[-1][1], o.nodes[8]), rcond=None)[0]
            return (a12[2]/a12[0]*a11[0] if opt else (a12[1]*(x10-x11)-a12[2]*a11[1])/(a12[2]*a11[0])*1.0*(1 if True else 0)), o
        xs = np.linspace(-.9, 1.9, 57)+.0031; v = np.array([e(x)[0] for x in xs]); sgn.append(v)
        for i in range(len(xs)-1):
            if v[i]*v[i+1] < 0:
                try: r = brentq(lambda x: e(x)[0], xs[i], xs[i+1], xtol=1e-14)
                except ValueError: continue
                val, o = e(r)
                if abs(val) > 1e-8: continue
                nd = o.nodes; M6 = np.array([g[:6] for q, g in o.F if q >= 6]); M7 = np.array([g for q, g in o.F if q >= 7])
                d = min(abs(nd[a]-nd[b]) for a in range(1, 8) for b in range(a)if not (a == 1)); s6, s7 = np.linalg.svd(M6)[1][-1], np.linalg.svd(M7)[1][-1]
                if d > 1e-3 and min(abs(np.array(nd))) > 1e-3 and s6 > 1e-6 and s7 > 1e-6: found += 1; ex.append((np.round(nd, 5), '%.1e %.1e %.1e' % (d, s6, s7)))
    print('opt', opt, 'parameter sets', T, 'nondegenerate zeros found', found)
    for q in ex[:4]: print('   nodes', *q)
