"""Usage: python stationary.py SEARCH_DIR BOUND zfile [zfile ...]
Is a follow-up end point a stationary point of 0.5|r|^2 (r = order conditions, D(1), bound penalty)?"""
import sys, numpy as np
sys.path.insert(0, sys.argv[1])
from reduced_search_fast import make_parts
from rkjit import TriJac, residual_fn
s, p, bound = 12, 9, float(sys.argv[2])
tj = TriJac(s, p); rf = residual_fn(tj); both, dboth = make_parts(s, bound)
for path in sys.argv[3:]:
    z = np.array([float(l) for l in open(path) if l.strip()])
    x, e = both(z); dx, de = dboth(z)
    r_, Jx = tj(np.asarray(x)); r = np.concatenate([r_.copy(), np.asarray(e)])
    J = np.vstack([Jx @ np.asarray(dx), np.asarray(de)])
    g = J.T @ r; sv = np.linalg.svd(J, compute_uv=False)
    nb = int(np.sum(np.abs(np.asarray(x)) > bound))
    # Gauss-Newton step (min-norm) and whether it reduces |r|
    step = -np.linalg.lstsq(J, r, rcond=1e-12)[0]
    x2, e2 = both(z + step); r2 = np.concatenate([rf(np.asarray(x2)), np.asarray(e2)])
    print(path.split('/')[-1])
    print(f"  |r| = {np.linalg.norm(r):.3e}  max order res = {np.max(np.abs(r_)):.3e}  coords beyond bound: {nb}")
    print(f"  |J^T r| = {np.linalg.norm(g):.3e},  |J^T r| / (|J| |r|) = {np.linalg.norm(g)/(sv[0]*np.linalg.norm(r)):.3e}")
    print(f"  singular values of J: largest {sv[0]:.2e}, smallest 5 {np.array2string(sv[-5:], precision=2)}")
    print(f"  full Gauss-Newton step: |step| = {np.linalg.norm(step):.2e}, |r| after = {np.linalg.norm(r2):.3e}")
