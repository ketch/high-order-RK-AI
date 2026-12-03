"""scipy MINPACK LM on a structured2 design, from the exported shared starts (timing arm).

Usage: python3 scipy_arm.py DESIGN k0 k1 max_nfev outdir
Same solver settings as ../calib_lm.py (xtol = ftol = gtol = 1e-15, success: max |residual| < 1e-9).
Log line: k scipy outcome max_residual cpu_seconds nfev njev ; solutions saved as full x.
"""
import os
import sys
import time

import numpy as np
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
import designs  # noqa: E402
import structured2 as S2  # noqa: E402


def main():
    name, k0, k1, nfev, outdir = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
    os.makedirs(outdir, exist_ok=True)
    d = designs.DESIGNS[name]
    S = S2.System(d, d["p"])
    Z = np.loadtxt(os.path.join(HERE, "data", f"starts_{name}.txt"))
    assert Z.shape[1] == S.nparams
    # the exported starts are System.random_start(default_rng([1, k])) on this machine
    assert np.array_equal(Z[k0], S.random_start(np.random.default_rng([1, k0])))
    log = open(os.path.join(outdir, f"log_scipy_{name}_k{k0}-{k1}.txt"), "a")
    print(f"# {name} max_nfev={nfev}", file=log, flush=True)
    il = np.tril_indices(S.s, -1)
    for k in range(k0, k1):
        t = time.process_time()
        res = least_squares(S.res, Z[k].copy(), jac=S.jac, method="lm", xtol=1e-15, ftol=1e-15, gtol=1e-15,
                            max_nfev=nfev)
        cpu = time.process_time() - t
        mx = np.max(np.abs(S.res(res.x)))
        out = "nonfinite" if not np.isfinite(mx) else ("ok" if mx < 1e-9 else "fail")
        print(f"{k} scipy {out} {mx:.3e} {cpu:.2f} {res.nfev} {res.njev}", file=log, flush=True)
        if out == "ok":
            A, b, c, _ = S.build(res.x)
            x = np.concatenate([np.asarray(A)[il], np.asarray(b)])
            np.savetxt(os.path.join(outdir, f"sol_scipy_{name}_k{k}.txt"), x, fmt="%.17e")


if __name__ == "__main__":
    main()
