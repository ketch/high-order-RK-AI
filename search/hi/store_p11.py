"""Refine (Gauss-Newton on the full tableau, hi/refine_p11.py logic) and store an order-11 solution in
search/solutions/ with a header. Usage: python hi/store_p11.py SOLFILE DESIGN START SOLVER_RES OUTNAME RUNDIR"""
import sys
import numpy as np
sys.path.insert(0, ".")
from rkjit import TriJac, residual_fn

src, design, k, r0, dst, rundir = sys.argv[1:7]
x = np.loadtxt(src, comments="#")
s = int(round((-1 + np.sqrt(1 + 8 * len(x))) / 2))
tj = TriJac(s, 11)
best = x.copy(); r, J = tj(x); rb = np.max(np.abs(r))
for _ in range(6):
    x = x + np.linalg.lstsq(J, -r, rcond=1e-12)[0]
    r, J = tj(x)
    if np.max(np.abs(r)) < rb:
        best, rb = x.copy(), np.max(np.abs(r))
x = best
r11 = np.max(np.abs(residual_fn(tj)(x)))
r12 = np.max(np.abs(residual_fn(TriJac(s, 12))(x)[3047:]))
assert r11 < 1e-11 and r12 > 1e-3, (r11, r12)
hdr = (f"# explicit RK, {s} stages, order 11 (numerical). Source: structured search (search/designs_hi.py design {design},\n"
       f"# search/structured2.py with incremental_point builder, NonlinearSolve geodesic LM, reverse kernel), start {k},\n"
       f"# workstation run {rundir}, 2026-12-03. Solver max|res| {float(r0):.3e}; then Gauss-Newton on the full\n"
       f"# tableau (search/hi/store_p11.py), giving max|gamma b.Phi - 1| over the 3047 trees of order <= 11 = {r11:.2e} (rkjit).\n"
       f"# Order 12 fails: max residual over the 4766 trees of order 12 = {r12:.3g}. Not certified (floating point only).\n"
       f"# Layout (rkjit): strict lower part of A row by row ({s*(s-1)//2} numbers), then b ({s} numbers).")
with open("solutions/" + dst, "w") as f:
    f.write(hdr + "\n")
    for v in x:
        f.write(repr(float(v)) + "\n")
assert np.array_equal(np.loadtxt("solutions/" + dst, comments="#"), x)
print(dst, f"order<=11 {r11:.2e} order 12 {r12:.3g} max|A| {np.abs(x).max():.3g}")
