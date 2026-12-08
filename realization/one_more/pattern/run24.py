"""Starts for the 12x12 system of join14np.py (order 14, 24 stages), wider nodes, early stop.  python3 run24.py seed seconds"""
import sys, time, numpy as np, join14np as Q
from scipy.optimize import least_squares
seed, sec = int(sys.argv[1]), float(sys.argv[2]); rng = np.random.default_rng(seed)
for opts in ((0, 0), (0, 1), (1, 1)):
    t0 = time.time(); R = []
    while time.time()-t0 < sec/3:
        y = Q.start(rng)+.4*rng.normal(size=12)
        s = least_squares(Q.res, y, args=(opts,), x_scale=.1, max_nfev=25)
        if abs(s.fun).max() < .05: s = least_squares(Q.res, s.x, args=(opts,), x_scale=.1, max_nfev=150, ftol=1e-15, xtol=1e-15, gtol=1e-15)
        m = abs(s.fun).max(); R.append(m)
        if m < 1e-9:
            a, b = Q.half(s.x[:6], opts[0])[0], Q.half(s.x[6:], opts[1])[0]; sv = np.linalg.svd(s.jac, compute_uv=False)
            si = [np.linalg.svd(np.array([g[:j]/np.linalg.norm(g[:j]) for k, g in o.F if k >= j]))[1][-1] for o in (a, b) for j in (6, 7)]
            print('FOUND', opts, '%.0e' % m, np.round(a.nodes, 4), np.round(b.nodes, 4), 'J %.0e..%.0e' % (sv[0], sv[-1]), 'independence', ['%.0e' % x for x in si], flush=True); np.save(f'tmp/r24_{opts[0]}{opts[1]}_s{seed}_{len(R)}.npy', s.x)
    print(opts, 'starts', len(R), 'smallest', ['%.0e' % x for x in sorted(R)[:5]], flush=True)
