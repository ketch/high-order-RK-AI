"""Normalized opening constraints when a B node is the local endpoint zero."""
from itertools import combinations
from shape import *

def equations(st,which,exc=None):
    h,q,rc,n,_=stage(st,exc)
    rows=local(n)
    if which=='D':
        # D=0: P=R=Z=0. Unknowns (T,s,beta,1).
        mat=[[y[j] for j in (1,3,4,6)] for y in rows]
        eq=[det([mat[i] for i in ix]) for ix in combinations(range(5),4)]
    else:
        # T=0: P=Z=0; homogeneous coordinates (D,R,s,beta,1).
        mat=[[y[j] for j in (1,2,3,4,6)] for y in rows]
        eq=[det(mat)]
        for ids in combinations(range(5),4):
            m=[mat[i] for i in ids]
            v=[(-1)**j*det([row[:j]+row[j+1:] for row in m]) for j in range(5)]
            eq.append(v[1]*v[4]-v[0]*v[2])
    return mat,eq,rc

def run(st):
    for w in ['D','T']:
        m,eq,rc=equations(st,w)
        gs=prim(eq)[1]
        print(st,w,'gcd',gs.deg(),[(v.deg(),str(v)[:55]) for v in gs.factors()] if gs else [],flush=True)
        if gs:
            vs=[v/gs for v in eq if v]
            rr=None
            for h in vs[1:]:
                r=vs[0].op(b'r',h)
                if r:rr=r if rr is None else r.gcd(rr)
            if rr:print('isolated projection',rr.deg(),[(v.deg(),str(v)[:60]) for v in rr.factors()],flush=True)
if __name__=='__main__':run(sys.argv[1])
