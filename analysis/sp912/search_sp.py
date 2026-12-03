"""Random-start least-squares search for the spine system Sp(p,s) (reduced unknowns, spinejit.Spine).

usage: python search_sp.py p s k0 k1 solver [opts]
    solver: lm (search/lm.py, Cholesky LM) | minpack (scipy least_squares method='lm')
    opts (key=value): n=0 (weight), fixcs=0|1 (impose c_s = 1), iters=3000, seed=1000,
                      c2=<float>|rand|lrand (fix c_2; rand = uniform(0.03, 0.3), lrand = log-uniform(0.02, 1.5), per start, own rng),
                      tik=<lam0> (Tikhonov continuation: minimize |r|^2 + lam |x|^2 for lam = lam0,
                      lam0/10, ..., 1e-14, each stage <= iters/10 LM iterations, then lam = 0),
                      inc=1 (incremental: solve the order < p rows first, then ramp the weight of the
                      order-p rows through 1e-3, 1e-2, 0.1, 0.3, 1, LM at each weight),
                      tag=..., outdir=.
Start k uses rng seed (seed + k), so identical starts are shared across solvers.
One output line per start:
  tag p s k success maxres maxcoef(full tableau) c_s c_2 iters time
Success: max |r| < 1e-10.  Successful x (reduced layout) saved to outdir/sol_<tag>_k<k>.npy.
"""
import os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "search"))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "search"))  # workstation layout
import numpy as np
from spinejit import Spine, random_start
from lm import lm

p, s, k0, k1 = map(int, sys.argv[1:5]); solver = sys.argv[5]
opt = dict(a.split("=") for a in sys.argv[6:])
n = int(opt.get("n", 0)); fixcs = int(opt.get("fixcs", 0)); iters = int(opt.get("iters", 3000))
seed = int(opt.get("seed", 1000)); outdir = opt.get("outdir", ".")
tag = opt.get("tag", f"{solver}_p{p}_s{s}_n{n}_f{fixcs}" + (f"_c2{opt['c2']}" if "c2" in opt else "") + (f"_tik{opt['tik']}" if "tik" in opt else "") + ("_inc" if opt.get("inc") == "1" else ""))
sp = Spine(s, p, n)
free = np.ones(sp.nx, bool)
fixed = {}
if fixcs:
    fixed[s - 2] = 1.0  # c_s is the last c entry
c2opt = opt.get("c2")
if c2opt is not None:
    fixed[0] = None if c2opt in ("rand", "lrand") else float(c2opt)
for q in fixed: free[q] = False
def full(y):
    x = np.empty(sp.nx); x[free] = y
    for q, v in fixed.items(): x[q] = v
    return x
fun = lambda y: sp.res(full(y))
def jac(y):
    _, J = sp(full(y)); return J[:, free].copy()

for k in range(k0, k1):
    rng = np.random.default_rng(seed + k)
    A, b = random_start(s, rng)
    if fixcs:  # rescale so that c_s = 1 at the start
        A[-1] *= 1.0 / A[-1].sum()
    if c2opt is not None:
        g = np.random.default_rng(10**6 + seed + k)
        fixed[0] = g.uniform(0.03, 0.3) if c2opt == "rand" else (np.exp(g.uniform(np.log(0.02), np.log(1.5))) if c2opt == "lrand" else float(c2opt))
        A[1, 0] = fixed[0]
    x0 = sp.from_full(A, b)[free]
    t0 = time.time(); it = -1; status = ""
    try:
        if opt.get("inc") == "1":
            top = (sp.L + 2) == p
            y = x0.copy(); it = 0
            for wtop in (0.0, 1e-3, 1e-2, 0.1, 0.3, 1.0):
                sc = np.where(top, wtop, 1.0)
                y, i1, _, _ = lm(lambda z: sc * fun(z), lambda z: sc[:, None] * jac(z), y, "chol", iters // 3 if wtop < 1 else iters)
                it += i1
        elif "tik" in opt:
            lam = float(opt["tik"]); y = x0.copy(); it = 0
            while lam >= 1e-14:
                sl = np.sqrt(lam)
                ft = lambda y: np.concatenate([fun(y), sl * y])
                jt = lambda y: np.vstack([jac(y), sl * np.eye(len(y))])
                y, i1, _, _ = lm(ft, jt, y, "chol", iters // 10); it += i1
                lam /= 10
            y, i1, _, _ = lm(fun, jac, y, "chol", iters); it += i1
        elif solver == "lm":
            y, it, nf, nj = lm(fun, jac, x0, "chol", iters)
        else:
            from scipy.optimize import least_squares
            R = least_squares(fun, x0, jac=jac, method="lm", max_nfev=iters, xtol=1e-15, ftol=1e-15, gtol=1e-15)
            y, it = R.x, R.nfev
        r = fun(y)
        mr = np.max(np.abs(r)) if np.all(np.isfinite(r)) else np.inf
    except np.linalg.LinAlgError:
        y = x0; mr = np.inf; status = "cholfail"
    x = full(y)
    Af, bf, cf = sp.to_full(x)
    mc = max(np.max(np.abs(Af)), np.max(np.abs(bf))) if np.all(np.isfinite(x)) else np.inf
    ok = int(mr < 1e-10)
    print(f"{tag} {p} {s} {k} {ok} {mr:.3e} {mc:.3e} {cf[-1]:.6f} {cf[1]:.3e} {it} {time.time()-t0:.2f} {status}", flush=True)
    if ok:
        np.save(os.path.join(outdir, f"sol_{tag}_k{k}.npy"), x)
