"""Projected search toward a deletable stage along the order-11 solution family (order-11 searcher, 2026-12-04).

Notation: x = (strict lower A row by row, then b) of an s-stage method, r(x) the 3047 order-<=11 residuals
(rkjit TriJac), J = dr/dx. For stage i, d_i(x) = (b_i, a_{i+1,i}, ..., a_{s,i}); d_i = 0 means stage i can be
deleted, leaving an (s-1)-stage method of order 11. We minimize phi_i = |d_i|^2 on {r = 0}:
  1. tangent space N = right singular vectors of J with sigma < tol_null * sigma_max;
  2. step z = argmin |d_i + G N z| (G selects d_i), scaled to length <= rho (trust radius);
  3. corrector: minimum-norm Gauss-Newton steps x <- x - J^+ r until max|r| < 1e-11 (at most 8);
  4. accept if the corrector converged and phi_i decreased (rho *= 1.5, at most rho_max), else rho /= 2.
Stops when phi_i < 1e-20 (deletion found), rho < 1e-9, or after maxsteps. Same scheme as search/projected.py
(search/PROJECTED.md), which failed at (9,13); here applied to the 18-stage order-11 methods.

Usage: python deletion_path.py SOLFILE STAGE(1-based) [maxsteps] [outprefix]
"""
import sys
import time

import numpy as np

sys.path.insert(0, sys.argv[5] if len(sys.argv) > 5 else "..")
from rkjit import TriJac  # noqa: E402

f, stage = sys.argv[1], int(sys.argv[2])
maxsteps = int(sys.argv[3]) if len(sys.argv) > 3 else 1500
outp = sys.argv[4] if len(sys.argv) > 4 else None
x = np.loadtxt(f, comments="#")
s = int(round((-1 + np.sqrt(1 + 8 * len(x))) / 2))
tj = TriJac(s, 11)
il = np.tril_indices(s, -1)
nA = len(il[0])
pos = {(i, j): k for k, (i, j) in enumerate(zip(*il))}
i0 = stage - 1
sel = np.array([nA + i0] + [pos[(r_, i0)] for r_ in range(i0 + 1, s)])


def correct(x):
    for _ in range(8):
        r, J = tj(x)
        if np.abs(r).max() < 1e-11:
            return x, True
        x = x - np.linalg.lstsq(J, r, rcond=1e-10)[0]
    r, _ = tj(x)
    return x, np.abs(r).max() < 1e-11


x, ok = correct(x)
assert ok, "start point does not converge under the corrector"
phi = float(x[sel] @ x[sel])
rho, rho_max = 0.05, 0.5
t0 = time.time()
print(f"# {f} stage {stage}: phi0 {phi:.3e} |d| entries {len(sel)}", flush=True)
for it in range(maxsteps):
    r, J = tj(x)
    sv, Vt = np.linalg.svd(J, full_matrices=False)[1:]
    k = int(np.sum(sv > 1e-9 * sv[0]))
    N = Vt[k:].T
    G = N[sel]
    z = np.linalg.lstsq(G, -x[sel], rcond=None)[0]
    step = N @ z
    nz = np.linalg.norm(step)
    if nz > rho:
        step *= rho / nz
    xt, ok = correct(x + step)
    phit = float(xt[sel] @ xt[sel]) if ok else np.inf
    if ok and phit < phi:
        x, phi = xt, phit
        rho = min(rho * 1.5, rho_max)
    else:
        rho /= 2
    if it % 20 == 0 or phi < 1e-20 or rho < 1e-9:
        print(f"it {it} phi {phi:.3e} rho {rho:.1e} null {s * (s + 1) // 2 - k} max|x| {np.abs(x).max():.2f} "
              f"({time.time() - t0:.0f} s)", flush=True)
    if phi < 1e-20 or rho < 1e-9:
        break
print(f"# end: phi {phi:.3e}, |d|max {np.abs(x[sel]).max():.3e}, max|x| {np.abs(x).max():.2f}", flush=True)
if outp:
    np.savetxt(f"{outp}_stage{stage}.txt", x, fmt="%.17g", header=f"deletion path end, stage {stage}, phi {phi:.3e}")
