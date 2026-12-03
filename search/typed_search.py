"""Multi-start LM search for explicit RK methods of a given Khashin type.

Usage: python3 typed_search.py s p TYPE nstarts seed outdir [--bound=50] [--omega=1] [--maxfev=3000]
TYPE lists r_3..r_{p-1} (r_2 = 1 implied), e.g. 1,2,2,2,2,1 for the known (9,13) methods.
The type enters as upper bounds dim M'_k <= m_k; see typed.py.
Log line per start: k  max|order res|  max|rank res|  max|coef|  nfev  seconds.
A start counts as a success if max|order res| < 1e-10 and max|rank res| < 1e-8; its x is saved.
"""
import os
import sys
import time

import numpy as np
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from search import random_start  # noqa: E402
from typed import make_typed_residual, parse_type  # noqa: E402


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opts = dict(a[2:].split("=") for a in sys.argv[1:] if a.startswith("--"))
    s, p = int(args[0]), int(args[1])
    typ = args[2]
    nstarts, seed = int(args[3]), int(args[4])
    outdir = args[5]
    bound = float(opts.get("bound", 50))
    omega = float(opts.get("omega", 1))
    maxfev = int(opts.get("maxfev", 3000))
    r, kmax = parse_type(typ, p)
    assert kmax == p - 1, "TYPE must list r_3..r_{p-1}"
    os.makedirs(outdir, exist_ok=True)
    F, J, T, m, q, nord = make_typed_residual(s, p, r, kmax, seed=seed, omega=omega, bound=bound)
    fun = lambda x: np.asarray(F(x))
    jac = lambda x: np.asarray(J(x))
    rng = np.random.default_rng(seed)
    tag = typ.replace(",", "")
    log = open(os.path.join(outdir, f"log_s{s}_p{p}_t{tag}_seed{seed}.txt"), "a")
    print(f"# s={s} p={p} type r_3..r_{p-1}={typ} m={m} bound={bound} omega={omega} maxfev={maxfev}",
          file=log, flush=True)
    for k in range(nstarts):
        x0 = random_start(rng, s, "nodes")
        t0 = time.time()
        res = least_squares(fun, x0, jac=jac, method="lm", xtol=1e-15, ftol=1e-15, gtol=1e-15,
                            max_nfev=maxfev)
        x = res.x
        rv = fun(x)
        ro = np.max(np.abs(rv[:nord]))
        rt = np.max(np.abs(np.asarray(T(x))))
        print(f"{k} {ro:.3e} {rt:.3e} {np.max(np.abs(x)):.2e} {res.nfev} {time.time() - t0:.1f}",
              file=log, flush=True)
        if ro < 1e-10 and rt < 1e-8:
            np.save(os.path.join(outdir, f"sol_s{s}_p{p}_t{tag}_seed{seed}_{k}.npy"), x)


if __name__ == "__main__":
    main()
