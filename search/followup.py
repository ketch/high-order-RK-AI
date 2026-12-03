"""Continue selected starts of search.py for many more LM iterations and report the trajectory.

Usage: python3 followup.py s p seed k1 [k2 ...]
Recreates start k of search.py with the same seed (same generator sequence), then runs LM in
chunks of 5000 evaluations, printing max residual and max |coefficient| after each chunk, so one
can see whether it converges or drifts to infinity.
"""
import os
import sys

import numpy as np
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from rkorder import make_residual  # noqa: E402
from search import random_start  # noqa: E402


def main():
    s, p, seed = map(int, sys.argv[1:4])
    ks = [int(a) for a in sys.argv[4:]]
    f, J, _ = make_residual(s, p)
    fun = lambda x: np.asarray(f(x))
    jac = lambda x: np.asarray(J(x))
    rng = np.random.default_rng(seed)
    starts = [random_start(rng, s, "nodes") for _ in range(max(ks) + 1)]
    for k in ks:
        x = starts[k]
        for chunk in range(12):
            res = least_squares(fun, x, jac=jac, method="lm", xtol=1e-15, ftol=1e-15, gtol=1e-15,
                                max_nfev=5000)
            x = res.x
            mx = np.max(np.abs(fun(x)))
            print(f"seed {seed} k {k} chunk {chunk}: max residual {mx:.3e}  max|coef| {np.max(np.abs(x)):.3e}"
                  f"  status {res.status}", flush=True)
            if mx < 1e-12 or res.status != 0:
                break
        if mx < 1e-10:
            np.save(os.path.join(HERE, f"CANDIDATE_s{s}_p{p}_seed{seed}_{k}.npy"), x)
            print("*** candidate saved ***", flush=True)


if __name__ == "__main__":
    main()
