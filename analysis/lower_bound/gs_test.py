"""Random-start MINPACK LM on the spine system of order p, s stages, with left weight omega = alpha - t.

usage: python gs_test.py p s alpha k0 k1 [iters=4000] [seed=0] [outdir=.]
    alpha = 'free' (alpha is an unknown, started uniformly in [-1, 2]) or a float.
Line per start: p s alphaarg k ok maxres maxcoef alpha c_s c_2 nfev time
ok: max|r| < 1e-11 and max|coef| < 1e3 (coefficients of the full tableau, and |alpha|).
"""
import os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as F
import numpy as np
from scipy.optimize import least_squares
from gspine import GSpine
from spinejit import random_start

p, s = map(int, sys.argv[1:3]); aarg = sys.argv[3]; k0, k1 = map(int, sys.argv[4:6])
opt = dict(a.split("=") for a in sys.argv[6:])
iters = int(opt.get("iters", 4000)); seed = int(opt.get("seed", 0)); outdir = opt.get("outdir", ".")
if aarg == "free":
    g = GSpine(s, p, [F(1)], [F(0), F(1)])
else:
    a = F(aarg)
    g = GSpine(s, p, None, [a, F(-1)])
for k in range(k0, k1):
    rng = np.random.default_rng(seed * 100003 + k)
    A, b = random_start(s, rng)
    x0 = g.sp.from_full(A, b)
    if aarg == "free":
        x0 = np.append(x0, rng.uniform(-1, 2))
    t0 = time.time()
    meth = "lm" if g.nw >= g.nx else "trf"
    try:
        R = least_squares(g.res, x0, jac=lambda x: g(x)[1], method=meth, max_nfev=iters,
                          xtol=1e-15, ftol=1e-15, gtol=1e-15)
        x = R.x; nf = R.nfev; r = g.res(x)
        mr = np.max(np.abs(r)) if np.all(np.isfinite(r)) else np.inf
    except Exception as e:
        print("ERR", repr(e), file=sys.stderr); x = x0; nf = -1; mr = np.inf
    Af, bf, cf = g.sp.to_full(x[:g.sp.nx])
    al = x[-1] if aarg == "free" else float(F(aarg))
    mc = max(np.max(np.abs(Af)), np.max(np.abs(bf)), abs(al)) if np.all(np.isfinite(x)) else np.inf
    ok = int(mr < 1e-11 and mc < 1e3)
    print(f"{p} {s} {aarg} {k} {ok} {mr:.3e} {mc:.3e} {al:.6f} {cf[-1]:.6f} {cf[1]:.3e} {nf} {time.time()-t0:.2f}", flush=True)
    if ok:
        np.save(os.path.join(outdir, f"gsol_p{p}_s{s}_a{aarg}_k{k}.npy"), x)
