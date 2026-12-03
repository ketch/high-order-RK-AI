"""Levenberg-Marquardt on the (s,p) order conditions in mpmath (full coordinates x = (A, b)), exact Jacobian
from rkfast. Start: reduced point z (file, one value per line) mapped to x by reduced.build. Prints the
residual and max|coef| each iteration: tests whether a float64-stagnated near-miss continues toward a solution.
Usage: python lm_mp.py SEARCH_DIR zfile s p dps iters"""
import sys
sys.path.insert(0, sys.argv[1])
import numpy as np, mpmath as mp
from reduced import build
from rkfast import Evaluator
zf, s, p, dps, iters = sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
mp.mp.dps = dps
z = np.array([float(l) for l in open(zf) if l.strip()])
A, b = build(z, s); A = np.asarray(A); b = np.asarray(b); il = np.tril_indices(s, -1)
x = np.array([mp.mpf(float(v)) for v in np.concatenate([A[il], b])], dtype=object)
E = Evaluator(s, p, dtype=object, one=mp.mpf(1)); n = len(x)
lam = mp.mpf("1e-6")
r, J = E.residual_jacobian(x); f = mp.fsum(v * v for v in r)
print(f"start: max|r| = {mp.nstr(max(abs(v) for v in r), 4)}  max|coef| = {mp.nstr(max(abs(v) for v in x), 4)}", flush=True)
for it in range(iters):
    Jm = mp.matrix(J.tolist()); G = Jm.T * Jm; g = Jm.T * mp.matrix(list(r))
    while True:
        H = G.copy()
        for i in range(n): H[i, i] += lam * (1 + G[i, i])
        dx = mp.lu_solve(H, g)
        xt = np.array([x[i] - dx[i] for i in range(n)], dtype=object)
        rt = E.residual(xt); ft = mp.fsum(v * v for v in rt)
        if ft < f:
            x, f = xt, ft; lam = max(lam / 3, mp.mpf("1e-40")); break
        lam *= 4
        if lam > 1e20: break
    r, J = E.residual_jacobian(x)
    print(f"iter {it}: max|r| = {mp.nstr(max(abs(v) for v in r), 4)}  max|coef| = {mp.nstr(max(abs(v) for v in x), 4)}  lambda = {mp.nstr(lam, 2)}", flush=True)
    if lam > 1e20: print("no decrease possible"); break
