"""Continue near-miss starts of structured2.run for many more LM iterations.

Usage: python3 followup2.py DESIGN seed k outdir
Recreates start k of structured2.run(design, ..., seed) (same generator sequence), then runs LM in
chunks of 5000 evaluations and prints max residual and max |a_ij| after each chunk, to show whether
it converges to a finite method or drifts to infinity. Saves the final tableau.
"""
import os
import sys

import numpy as np
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import designs  # noqa: E402
import structured2 as S2  # noqa: E402


def main():
    name, seed, k, outdir = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    d = designs.DESIGNS[name]
    S = S2.System(d, d["p"])
    rng = np.random.default_rng(seed)
    xs = [S.random_start(rng) for _ in range(k + 1)]   # run() draws start 0 first, then one per start
    x = xs[k]
    fun = lambda y: np.asarray(S.res(y))
    jac = lambda y: np.asarray(S.jac(y))
    for chunk in range(20):
        res = least_squares(fun, x, jac=jac, method="lm", xtol=1e-15, ftol=1e-15, gtol=1e-15,
                            max_nfev=5000)
        x = res.x
        A, b, c, _ = S.build(x)
        mx = np.max(np.abs(fun(x)))
        print(f"{name} k={k} chunk {chunk}: max residual {mx:.3e}  max|A| {np.max(np.abs(np.asarray(A))):.3e}"
              f"  status {res.status} nfev {res.nfev}", flush=True)
        if mx < 1e-13 or res.status != 0 and res.nfev < 5000 and chunk > 0:
            break
    np.savez(os.path.join(outdir, f"fu2_{name}_k{k}.npz"), A=np.asarray(A), b=np.asarray(b),
             c=np.asarray(c), x=x, maxres=mx)


if __name__ == "__main__":
    main()
