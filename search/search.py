"""Multi-start Levenberg-Marquardt search for explicit RK methods with s stages and order p.

Usage: python3 search.py s p nstarts seed [outdir] [--unweighted] [--init=uniform|nodes] [--coefcap=C]
--coefcap=C abandons a start as soon as LM evaluates a point with max|x| > C (Zhang's RKTKSearch
abandons runs whose coefficients exceed 100); such starts are logged with the word CAPPED.
Calibration (ZHANG_IDEAS.md, 9600 starts): --coefcap=100 halves CPU time but loses about half the
successes, so it does not lower the cost per success; --unweighted is no better and is worse at
(8,11). The defaults (weighted, no cap) remain the recommended settings.
Writes one line per start to outdir/log_s{s}_p{p}_seed{seed}.txt:
    start  final_rms  max_abs  nfev  seconds
and saves x for every start with max_abs < 1e-10 as .npy.
"""
import os
import sys
import time

import numpy as np
from scipy.optimize import least_squares

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rkorder import make_residual, nparams  # noqa: E402


class CoefCap(Exception):
    pass


def random_start(rng, s, mode):
    m = s * (s - 1) // 2
    if mode == "uniform":
        return rng.uniform(-1, 1, m + s)
    # "nodes": choose increasing nodes in (0,1], split each row sum randomly
    c = np.sort(rng.uniform(0, 1, s - 1))
    c = np.concatenate([[0.0], c])
    A = np.zeros((s, s))
    for i in range(1, s):
        w = rng.normal(size=i)
        w = w - w.mean() + 1.0 / i
        A[i, :i] = c[i] * w
    b = rng.uniform(-0.5, 1.0, s)
    b = b / b.sum()
    il = np.tril_indices(s, -1)
    return np.concatenate([A[il], b])


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    flags = [a for a in sys.argv[1:] if a.startswith("--")]
    s, p, nstarts, seed = map(int, args[:4])
    outdir = args[4] if len(args) > 4 else "."
    weighted = "--unweighted" not in flags
    mode = "nodes"
    coefcap = None
    for fl in flags:
        if fl.startswith("--init="):
            mode = fl.split("=", 1)[1]
        elif fl.startswith("--coefcap="):
            coefcap = float(fl.split("=", 1)[1])
    os.makedirs(outdir, exist_ok=True)
    f, J, ts = make_residual(s, p, weighted)
    def fun(x):
        if coefcap is not None and np.max(np.abs(x)) > coefcap:
            raise CoefCap(np.max(np.abs(x)))
        return np.asarray(f(x))
    jac = lambda x: np.asarray(J(x))
    rng = np.random.default_rng(seed)
    log = open(os.path.join(outdir, f"log_s{s}_p{p}_seed{seed}.txt"), "a")
    print(f"# s={s} p={p} conditions={len(ts)} unknowns={nparams(s)} weighted={weighted} init={mode}"
          f" coefcap={coefcap}",
          file=log, flush=True)
    for k in range(nstarts):
        x0 = random_start(rng, s, mode)
        t0 = time.time()
        try:
            res = least_squares(fun, x0, jac=jac, method="lm", xtol=1e-15, ftol=1e-15, gtol=1e-15,
                                max_nfev=4000)
        except CoefCap as e:
            print(f"{k} inf inf - {time.time() - t0:.1f} maxcoef={e.args[0]:.2e} CAPPED", file=log, flush=True)
            continue
        x = res.x
        r = fun(x)
        rms, mx, nfev = np.sqrt(np.mean(r**2)), np.max(np.abs(r)), res.nfev
        print(f"{k} {rms:.3e} {mx:.3e} {nfev} {time.time() - t0:.1f} maxcoef={np.max(np.abs(x)):.2e}",
              file=log, flush=True)
        if mx < 1e-10:
            np.save(os.path.join(outdir, f"sol_s{s}_p{p}_seed{seed}_{k}.npy"), x)


if __name__ == "__main__":
    main()
