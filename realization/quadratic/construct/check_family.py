"""Builds the systems of sequences.json, tests admissibility from the definition, joins them and tests all caterpillar conditions.
Usage: python3 check_family.py EMIN EMAX      (orders 2e+1 and 2e+2 for e = EMIN..EMAX)"""
import json,time
from tools import *
from layers_opt import BASES
seq=json.load(open('sequences.json'))
def system(e,b=''):
    n,key,vs=seq[f'{e}{b}']; A=build(key,BASES[key][0],[tuple(x) for x in vs],e,seed=e+1) if vs else base(key)
    assert len(A)==n; return A
if __name__=="__main__":
    a,b=int(sys.argv[1]),int(sys.argv[2]); S={}; S2={}
    for e in range(max(a-1,0),b+1):
        t=time.time(); S[e]=A=system(e); S2[e]=system(e,'b'); pr=profile(A,e+1); d=[x-j-1 for j,(x,_) in enumerate(pr)]
        assert pr[e]==(len(A),True) and not pr[e+1][1]
        for j in range(e-1): dl=d[j+2]-d[j]; assert j+1<=dl*dl+3*dl+1        # Theorem 1 of superlinear/PROOF.md
        print(f"e={e}: {len(A)} stages, dim E_e = {pr[e][0]}, admissible at e, not at e+1; dim F_j: {d[:e+1]}",flush=True)
        for e2 in (e-1,e):
            if e<a or e2<0: continue
            M,w,k=join(S[e],e,S2[e2],e2); ok=check_order(M,w,k); assert ok; hi=check_order(M,w,k+1)
            print(f"   order {k+1}: {len(M)} stages = {len(S[e])}+{len(S2[e2])}+{len(M)-len(S[e])-len(S2[e2])}; all conditions hold; order {k+2} holds: {hi}   [{time.time()-t:.1f} s]",flush=True)
