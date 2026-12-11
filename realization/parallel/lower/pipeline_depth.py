"""Depth and level widths of the pipeline systems (realization/quadratic/construct, Theorem 1, `pipeline`) and of the
joined methods (Theorem 2 there), which satisfy the caterpillar conditions of order 2k+2.
Exact modulo the prime of tools.py [M]. For the lifted rational parameters: a nonzero residue is a nonzero rational,
so the computed longest chain is a LOWER bound for the depth over Q, and the computed widths of the longest-chain
levels are not certified over Q (a zero residue could hide a nonzero entry). See NOTES.md for what is claimed.
Usage: python3 pipeline_depth.py K1 K2 ..."""
import sys, time
sys.path.insert(0, '../../quadratic/construct')
from tools import *
from layers_opt import pipeline, r
def levels(A):
    s = len(A); lev = [0]*s
    for i in range(s):
        lev[i] = max([lev[j]+1 for j in range(i) if int(A[i][j]) % P != 0], default=0)
    return lev
for k in map(int, sys.argv[1:]):
    t0 = time.time()
    n = pipeline(k); s = System(base('one'), 0, n, seed=k); v = 1
    while s.f < k: s.add_layer(v, k); v += 1
    A = s.matrix(); lev = levels(A); D = max(lev)+1
    w = [lev.count(l) for l in range(D)]
    M, b, K = join(A, k, A, k)
    ok = check_order(M, b, K) and not check_order(M, b, K+1)
    levM = levels(M); DM = max(levM)+1
    wM = [levM.count(l) for l in range(DM)]
    p = K + 1
    print(f"k={k} r_k={r(k)}: pipeline {n} stages depth {D} maxwidth {max(w)} | joined: linear order {p} "
          f"(conditions hold through {p}, fail at {p+1}: {ok}), {len(M)} stages, depth {DM} = p+{DM-p}, max width {max(wM)} "
          f"[{time.time()-t0:.0f}s]", flush=True)
    print("   pipeline widths:", w, flush=True)
