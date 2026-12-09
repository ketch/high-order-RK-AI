"""Deterministic rerun of realization/connections/depth_search.py.

Same residual function, same random starts (numpy default_rng(seed), normal(scale=0.5)),
same least_squares call, but a fixed number of starts with no 50-second cutoff, so that the
counts can be compared with the logs start by start.  Additionally prints, for each start,
the max residual and the largest |coefficient| of the end point, so one can see whether
near-solutions have growing coefficients (approach to a solution at infinity).
Usage: python3 rerun_depth_search.py p w1,...,w_{p-1} starts seed [max_nfev]
"""
import sys
import os
import numpy as np
from scipy.optimize import least_squares

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'connections'))
from depth_search import residual_fn  # noqa: E402

p = int(sys.argv[1])
widths = [int(t) for t in sys.argv[2].split(',')]
assert len(widths) == p - 1
profile = [1] + widths
starts = int(sys.argv[3])
rng = np.random.default_rng(int(sys.argv[4]))
max_nfev = int(sys.argv[5]) if len(sys.argv) > 5 else 4000
res, nvar = residual_fn(p, profile)
ok = 0
best = np.inf
per = []
for st in range(starts):
    x0 = rng.normal(scale=0.5, size=nvar)
    sol = least_squares(res, x0, method='lm', xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=max_nfev)
    r = np.max(np.abs(sol.fun))
    best = min(best, r)
    ok += r < 1e-11
    per.append(f"{r:.1e}/{np.max(np.abs(sol.x)):.1e}/{sol.nfev}")
print(f"p={p} profile={profile} stages={sum(profile)} unknowns={nvar} starts={starts} "
      f"solved={ok} best_max_residual={best:.2e} max_nfev={max_nfev}")
print("  per start (max residual / max |x| / nfev):", ' '.join(per))
