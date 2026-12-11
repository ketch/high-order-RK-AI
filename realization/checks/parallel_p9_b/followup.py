"""Checker B: long continuation of chosen starts of search.py, to see where stalled points go.

Regenerates start k of (p, L, seed) exactly as search.py does (same generator calls in the same order), then runs
rounds of MINPACK LM (4000 evaluations each), printing after each round the residual, the largest coefficient, the
smallest level-1 node and the smallest same-level node gap. Saves the endpoint.
Usage: python3 followup.py p L seed rounds outdir k1 k2 ...
"""
import sys, os
import numpy as np
from scipy.optimize import least_squares
import search as S

p, L, seed, rounds, outdir = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
ks = [int(a) for a in sys.argv[6:]]
os.makedirs(outdir, exist_ok=True)
M = S.setup(p, L); rng = np.random.default_rng(seed)
starts = [S.start(M, rng, 'nodes' if k % 2 == 0 else 'rand') for k in range(max(ks) + 1)]
f = lambda x: S.resjac(M, x, jac=False); jf = lambda x: S.resjac(M, x)[1]
for k in ks:
    x = starts[k]
    for rd in range(rounds):
        sol = least_squares(f, x, jac=jf, method='lm', x_scale='jac', xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=4000)
        x = sol.x; d = S.describe(M, x); c = d['nodes']
        gaps = [abs(c[2 * l - 1] - c[2 * l]) for l in range(1, L + 1)]
        print(f"k{k} round {rd} res {np.abs(sol.fun).max():.3e} max|coef| {d['maxcoef']:.3g} min|c|L1 {d['minc1']:.2e} "
              f"gaps {' '.join(f'{g:.1e}' for g in gaps)}", flush=True)
        if np.abs(sol.fun).max() < 1e-13:
            break
    np.savetxt(os.path.join(outdir, f"p{p}_L{L}_s{seed}_k{k}_long.txt"), x, fmt='%.17e')
    xs, hist, rk = S.screen(M, x)
    print(f"k{k} screen {' '.join(f'{h:.1e}' for h in hist)} rank {rk}; nodes by level:", flush=True)
    for l in range(1, L + 1):
        print(f"   L{l} {c[2 * l - 1]:+.8f} {c[2 * l]:+.8f}", flush=True)
