"""Random-start LM search on the D(1), c_s = 1 branch of Sp(p,s) (d1sys.D1Sys).
usage: python d1search.py p s k0 k1 [iters=3000] [seed=2000] [tik=<lam0>] [outdir=.] [tag=..]
Start: random tableau as spinejit.random_start, rescaled so that c_s = 1, beta = b_s from it.
Output: tag p s k ok maxres_full_Sp maxcoef c_s c_2 iters time  (maxres over ALL spine conditions)
"""
import os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
for d in ("../../search", "search"):
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), d))
import numpy as np
from spinejit import random_start
from d1sys import D1Sys
from lm import lm

p, s, k0, k1 = map(int, sys.argv[1:5])
opt = dict(a.split("=") for a in sys.argv[5:])
iters = int(opt.get("iters", 3000)); seed = int(opt.get("seed", 2000)); outdir = opt.get("outdir", ".")
tag = opt.get("tag", f"d1_p{p}_s{s}" + (f"_tik{opt['tik']}" if "tik" in opt else ""))
D = D1Sys(s, p)
fun = D.res
def jac(t): return D.resjac(t)[1]
for k in range(k0, k1):
    A, b = random_start(s, np.random.default_rng(seed + k))
    A[-1] /= A[-1].sum()
    th0 = D.theta_from_x(D.sp.from_full(A, b))
    t0 = time.time(); it = 0
    try:
        th = th0.copy()
        if "tik" in opt:
            lam = float(opt["tik"])
            while lam >= 1e-14:
                sl = np.sqrt(lam)
                th, i1, _, _ = lm(lambda z: np.concatenate([fun(z), sl * z]),
                                  lambda z: np.vstack([jac(z), sl * np.eye(len(z))]), th, "chol", iters // 10)
                it += i1; lam /= 10
        th, i1, _, _ = lm(fun, jac, th, "chol", iters); it += i1
        x, _ = D.x_of(th); rf = D.sp.res(x)
        mr = np.abs(rf).max() if np.all(np.isfinite(rf)) else np.inf
    except (np.linalg.LinAlgError, FloatingPointError, ZeroDivisionError):
        x, _ = D.x_of(th0); mr = np.inf
    Af, bf, cf = D.sp.to_full(x)
    mc = max(np.abs(Af).max(), np.abs(bf).max()) if np.all(np.isfinite(x)) else np.inf
    ok = int(mr < 1e-10)
    print(f"{tag} {p} {s} {k} {ok} {mr:.3e} {mc:.3e} {cf[-1]:.6f} {cf[1]:.3e} {it} {time.time()-t0:.2f}", flush=True)
    if ok:
        np.save(os.path.join(outdir, f"sol_{tag}_k{k}.npy"), x)
