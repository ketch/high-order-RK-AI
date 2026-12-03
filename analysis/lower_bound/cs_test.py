"""Is c_s = 1 forced on Sp_n(p,s)?  Random-start MINPACK LM on the spine system with c_s fixed.

usage: python cs_test.py p s n cs k0 k1 [iters=4000] [seed=0] [outdir=.]
    cs = 'free' or a float (c_s is held fixed at that value).
Uses analysis/sp912/spinejit.py (reduced unknowns: c_2..c_s, a_ij for 2<=j<i, b_2..b_s;
residual ((n+m)!/z) b^T v_w - 1 over all spine words).
One line per start: p s n cs k ok maxres maxcoef c_s c_2 nfev time
ok: max|r| < 1e-11 and max |coef| < 1e3.  Solutions saved as sol_p{p}_s{s}_n{n}_cs{cs}_k{k}.npy.
"""
import os, sys, time
here = os.path.dirname(os.path.abspath(__file__))
for d in (os.path.join(here, "..", "sp912"), os.path.expanduser("~/rk_sp912"),
          os.path.join(here, "..", "..", "search"), os.path.expanduser("~/rk_sp912/search")):
    sys.path.insert(0, d)
import numpy as np
from scipy.optimize import least_squares
from spinejit import Spine, random_start

p, s, n = map(int, sys.argv[1:4]); csarg = sys.argv[4]; k0, k1 = map(int, sys.argv[5:7])
opt = dict(a.split("=") for a in sys.argv[7:])
iters = int(opt.get("iters", 4000)); seed = int(opt.get("seed", 0)); outdir = opt.get("outdir", ".")
sp = Spine(s, p, n)
free = np.ones(sp.nx, bool)
csval = None if csarg == "free" else float(csarg)
if csval is not None:
    free[s - 2] = False
def full(y):
    x = np.empty(sp.nx); x[free] = y
    if csval is not None: x[s - 2] = csval
    return x
fun = lambda y: sp.res(full(y))
def jac(y):
    _, J = sp(full(y)); return J[:, free].copy()
for k in range(k0, k1):
    rng = np.random.default_rng(seed * 100003 + k)
    A, b = random_start(s, rng)
    if csval is not None:
        A[-1] *= csval / A[-1].sum()
    x0 = sp.from_full(A, b)[free]
    t0 = time.time()
    try:
        meth = "lm" if sp.nw >= free.sum() else "trf"
        R = least_squares(fun, x0, jac=jac, method=meth, max_nfev=iters, xtol=1e-15, ftol=1e-15, gtol=1e-15)
        y = R.x; nf = R.nfev
        r = fun(y); mr = np.max(np.abs(r)) if np.all(np.isfinite(r)) else np.inf
    except Exception as e:
        print("ERR", repr(e), file=sys.stderr)
        y = x0; nf = -1; mr = np.inf
    x = full(y)
    Af, bf, cf = sp.to_full(x)
    mc = max(np.max(np.abs(Af)), np.max(np.abs(bf))) if np.all(np.isfinite(x)) else np.inf
    ok = int(mr < 1e-11 and mc < 1e3)
    print(f"{p} {s} {n} {csarg} {k} {ok} {mr:.3e} {mc:.3e} {cf[-1]:.6f} {cf[1]:.3e} {nf} {time.time()-t0:.2f}", flush=True)
    if ok:
        np.save(os.path.join(outdir, f"sol_p{p}_s{s}_n{n}_cs{csarg}_k{k}.npy"), x)
