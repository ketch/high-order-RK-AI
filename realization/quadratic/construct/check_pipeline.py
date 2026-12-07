"""Theorem 1 of NOTES.md: plain pipeline from one stage, 1 + sum r_i + T(r_k - 1) stages at k. Usage: python3 check_pipeline.py K1 K2 ..."""
from tools import *
from layers_opt import pipeline,r
import time
for k in map(int,sys.argv[1:]):
    t=time.time(); n=pipeline(k); s=System(base('one'),0,n,seed=k); v=1
    while s.f<k: s.add_layer(v,k); v+=1
    assert s.n==n and v-1==k+r(k)-1; A=s.matrix(); pr=profile(A,k+1); assert pr[k][1] and not pr[k+1][1] and (pr[k][0]==n or k<r(k)*(r(k)+1)//2)
    M,b,K=join(A,k,A,k); assert check_order(M,b,K) and not check_order(M,b,K+1)
    print(f"k={k}: {n} stages, dim E_k = {pr[k][0]}, admissible at k, not at k+1; joined with itself: order {K+1}, {len(M)} stages, all conditions hold, order {K+2} fails [{time.time()-t:.0f} s]",flush=True)
