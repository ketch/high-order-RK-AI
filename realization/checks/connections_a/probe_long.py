"""Continue selected starts of the seven-stage depth-6 search (seed 1) with a larger
evaluation budget, printing the max residual and max |coefficient| at checkpoints.
Usage: python3 probe_long.py w1,...,w5 seed start_index total_nfev
"""
import sys, os
import numpy as np
from scipy.optimize import least_squares
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'connections'))
from depth_search import residual_fn
widths = [int(t) for t in sys.argv[1].split(',')]
profile = [1] + widths
rng = np.random.default_rng(int(sys.argv[2]))
k = int(sys.argv[3]); total = int(sys.argv[4])
res, nvar = residual_fn(6, profile)
for _ in range(k + 1):
    x = rng.normal(scale=0.5, size=nvar)
done = 0
while done < total:
    sol = least_squares(res, x, method='lm', xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=4000)
    x = sol.x; done += sol.nfev
    print(f"nfev {done}: max residual {np.max(np.abs(sol.fun)):.3e}, max |x| {np.max(np.abs(x)):.3e}, status {sol.status}", flush=True)
    if sol.status != 0 and sol.nfev < 4000:
        break
