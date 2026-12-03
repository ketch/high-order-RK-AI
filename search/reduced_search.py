"""Multi-start LM search in the reduced parametrization of reduced.py.

Usage: python3 reduced_search.py s p nstarts seed outdir [--maxfev=3000] [--bound=50]
Log line per start: k  max|order res|  max|D(1) res|  max|coef|  nfev  seconds.
Success: max|order res| < 1e-10 and max|D(1)| < 1e-10; z is saved.
"""
import os
import sys
import time

import numpy as np
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from reduced import layout, make_reduced_residual  # noqa: E402


def start(rng, s):
    nc, aidx, nb = layout(s)
    c = rng.uniform(0, 1, nc)
    a = rng.uniform(-0.25, 0.25, len(aidx))
    b = rng.uniform(-0.2, 0.4, nb)
    b = b / b.sum()
    return np.concatenate([c, a, b])


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opts = dict(a[2:].split("=") for a in sys.argv[1:] if a.startswith("--"))
    s, p, nstarts, seed = map(int, args[:4])
    outdir = args[4]
    maxfev = int(opts.get("maxfev", 3000))
    bound = float(opts.get("bound", 50))
    os.makedirs(outdir, exist_ok=True)
    F, J, X, nord = make_reduced_residual(s, p, bound=bound)
    fun = lambda z: np.asarray(F(z))
    jac = lambda z: np.asarray(J(z))
    rng = np.random.default_rng(seed)
    log = open(os.path.join(outdir, f"log_s{s}_p{p}_seed{seed}.txt"), "a")
    print(f"# reduced s={s} p={p} bound={bound} maxfev={maxfev}", file=log, flush=True)
    for k in range(nstarts):
        z0 = start(rng, s)
        t0 = time.time()
        res = least_squares(fun, z0, jac=jac, method="lm", xtol=1e-15, ftol=1e-15, gtol=1e-15,
                            max_nfev=maxfev)
        z = res.x
        r = fun(z)
        ro, rd = np.max(np.abs(r[:nord])), np.max(np.abs(r[nord:nord + s]))
        x = np.asarray(X(z))
        print(f"{k} {ro:.3e} {rd:.3e} {np.max(np.abs(x)):.2e} {res.nfev} {time.time() - t0:.1f}",
              file=log, flush=True)
        if ro < 1e-10 and rd < 1e-10:
            np.save(os.path.join(outdir, f"sol_s{s}_p{p}_seed{seed}_{k}.npy"), z)


if __name__ == "__main__":
    main()
