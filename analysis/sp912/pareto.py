"""Tikhonov path for the spine system: minimize |r(x)|^2 + lam |x|^2 for lam = lam0 * 10^(-k/2),
k = 0, 1, ..., down to lam_min, warm-started; then lam = 0.  Records, per lam, the residual and the
size of the iterate.  Along this path, a finite solution shows up as |r| -> 0 at bounded |x|;
an "only at infinity" situation shows up as |r| decreasing while |x| grows without bound.

usage: python pareto.py p s k0 k1 [lam0=1e-2] [lammin=1e-16] [iters=1500] [seed=1000] [outdir=.]
Output lines: tag p s k lam maxres l2res |x|_2 maxcoef c_2 c_s
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
for d in ("../../search", "search"):
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), d))
import numpy as np
from spinejit import Spine, random_start
from lm import lm

p, s, k0, k1 = map(int, sys.argv[1:5])
opt = dict(a.split("=") for a in sys.argv[5:])
lam0 = float(opt.get("lam0", 1e-2)); lammin = float(opt.get("lammin", 1e-16))
iters = int(opt.get("iters", 1500)); seed = int(opt.get("seed", 1000)); outdir = opt.get("outdir", ".")
sp = Spine(s, p)
fun = sp.res
def jac(x): return sp(x)[1].copy()
for k in range(k0, k1):
    A, b = random_start(s, np.random.default_rng(seed + k))
    x = sp.from_full(A, b)
    lam = lam0; path = []
    while True:
        if lam > 0:
            sl = np.sqrt(lam)
            ft = lambda y: np.concatenate([fun(y), sl * y])
            jt = lambda y: np.vstack([jac(y), sl * np.eye(len(y))])
            try:
                x, _, _, _ = lm(ft, jt, x, "chol", iters)
            except np.linalg.LinAlgError:
                pass
        else:
            try:
                x, _, _, _ = lm(fun, jac, x, "chol", 4 * iters)
            except np.linalg.LinAlgError:
                pass
        r = fun(x); Af, bf, cf = sp.to_full(x)
        mc = max(np.abs(Af).max(), np.abs(bf).max())
        print(f"pareto {p} {s} {k} {lam:.2e} {np.abs(r).max():.3e} {np.linalg.norm(r):.3e} {np.linalg.norm(x):.3e} {mc:.3e} {cf[1]:.3e} {cf[-1]:.6f}", flush=True)
        if lam == 0:
            break
        lam = lam / np.sqrt(10)
        if lam < lammin:
            lam = 0.0
    if np.abs(r).max() < 1e-11:
        np.save(os.path.join(outdir, f"sol_pareto_p{p}_s{s}_k{k}.npy"), x)
