"""exact rational arithmetic: every rooted tree through order p, endpoint and dense output; failure at order p+1"""
import sys, time
from finite import *
for p in range(1, int(sys.argv[1])+1):
    t = time.time(); K, A, B, m = finite_method(p, exact=True, cap=130)
    bad = tree_residuals(K, A, B.sum(0), p+1); bd = tree_residuals(K, A, B, p, dense=True)
    assert all(bad[n] == 0 for n in range(1, p+1)) and not any(bd.values()) and bad[p+1]
    print(f"over Q, p={p}: {len(A)} stages, all conditions hold, {bad[p+1]} fail at order p+1; max |a_ij| = {float(max(abs(x) for x in A.flat)):.3g}; {time.time()-t:.1f}s", flush=True)
