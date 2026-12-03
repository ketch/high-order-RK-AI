"""Sp(p,s) on the branch c_s = 1, D(1), polynomial form: unknowns x (Spine reduced layout) with c_s = 1
fixed; residual = [spine rows with leftmost letter C and the empty word; w_D * D(1) rows j = 2..s-1],
D(1)_j = b_j (1 - c_j) - sum_{i>j} b_i a_ij.  (Rows with leftmost A follow from these; see d1sys.py.)
usage: python d1poly.py p s k0 k1 [iters=3000] [seed=2000] [wD=1] [full=0] [outdir=.]
   full=1: keep all spine rows (redundant) in addition to D(1).
"""
import os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
for d in ("../../search", "search"):
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), d))
import numpy as np
from spinejit import Spine, random_start
from lm import lm
p, s, k0, k1 = map(int, sys.argv[1:5])
opt = dict(a.split("=") for a in sys.argv[5:])
iters = int(opt.get("iters", 3000)); seed = int(opt.get("seed", 2000)); outdir = opt.get("outdir", ".")
wD = float(opt.get("wD", 1.0)); full = int(opt.get("full", 0))
tag = opt.get("tag", f"d1poly_p{p}_s{s}_wD{wD}_full{full}")
sp = Spine(s, p); nc = s - 1; M = (s - 1) * (s - 2) // 2
rows = np.arange(sp.nw) if full else np.array([0] + [w for w in range(1, sp.nw) if sp.op[w] == 1])
free = np.ones(sp.nx, bool); free[s - 2] = False
def full_x(y):
    x = np.empty(sp.nx); x[free] = y; x[s - 2] = 1.0; return x
def aidx(i, j):  # 0-based i >= 2, j >= 1
    return nc + (i - 2) * (i - 1) // 2 + (j - 1)
def d1(x):
    A, b, c = sp.to_full(x)
    return (b * (1 - c) - b @ A)[1:s - 1]
def d1jac(x):
    A, b, c = sp.to_full(x); Jd = np.zeros((s - 2, sp.nx))
    for j in range(1, s - 1):
        r = j - 1
        Jd[r, j - 1] = -b[j]                    # d/dc_j  (c_j is x[j-1])
        Jd[r, nc + M + j - 1] = 1 - c[j]        # d/db_j
        for i in range(j + 1, s):
            if j >= 1:
                Jd[r, aidx(i, j)] -= b[i]
            Jd[r, nc + M + i - 1] -= A[i, j]
    return Jd
def fun(y):
    x = full_x(y); return np.concatenate([sp.res(x)[rows], wD * d1(x)])
def jac(y):
    x = full_x(y); _, J = sp(x)
    return np.vstack([J[rows], wD * d1jac(x)])[:, free]
# FD check once
y = np.random.default_rng(1).uniform(0.1, 0.9, free.sum()); h = 1e-6
Jfd = np.array([(fun(y + h * e) - fun(y - h * e)) / (2 * h) for e in np.eye(len(y))]).T
assert np.abs(Jfd - jac(y)).max() < 1e-6 * np.abs(Jfd).max(), np.abs(Jfd - jac(y)).max()
for k in range(k0, k1):
    A, b = random_start(s, np.random.default_rng(seed + k)); A[-1] /= A[-1].sum()
    y0 = sp.from_full(A, b)[free]; t0 = time.time()
    try:
        y, it, _, _ = lm(fun, jac, y0, "chol", iters)
    except np.linalg.LinAlgError:
        y, it = y0, -1
    x = full_x(y); rf = sp.res(x); mr = np.abs(rf).max(); Af, bf, cf = sp.to_full(x)
    mc = max(np.abs(Af).max(), np.abs(bf).max()); ok = int(mr < 1e-10)
    print(f"{tag} {p} {s} {k} {ok} {mr:.3e} {mc:.3e} {cf[-1]:.6f} {cf[1]:.3e} {it} {time.time()-t0:.2f} D1={np.abs(d1(x)).max():.1e}", flush=True)
    if ok: np.save(os.path.join(outdir, f"sol_{tag}_k{k}.npy"), x)
