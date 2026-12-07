"""Own check mod P: Zhang's 15-stage DIRK of order 12: all rooted trees, and dim F_k from the definition (augmented vectors (column, polynomial))."""
import json,os
P,A,b,c=json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'zhang12_modP.json'))); n=len(b)
assert n==15 and all(A[i][j]==0 for i in range(n) for j in range(i+1,n)) and [sum(r)%P for r in A]==c
inv=lambda x:pow(x,P-2,P)
mul=lambda M,x:[sum(p*q for p,q in zip(r,x))%P for r in M]
def reduce(B,v):                                     # B: dict pivot -> vector with 1 at pivot
    v=v[:]
    for i in range(len(v)):
        if v[i]:
            if i in B: f=v[i]; v=[(x-f*y)%P for x,y in zip(v,B[i])]
            else: return i,v
    return None,v
def dims(A,c,z,K):
    L=K+2                                            # vector = (polynomial coefficients reversed first, then column); pivots in the column part = F_k
    B={}; new=[[1]+[0]*(L-1)+z]; out=[]
    for k in range(K+1):
        nxt=[]
        for v in new:
            i,w=reduce(B,v)
            if i is None: continue
            f=inv(w[i]); w=[x*f%P for x in w]; B[i]=w; nxt.append(w)
        out.append((len([i for i in B if i<L]),len([i for i in B if i>=L])))
        new=[]
        for w in nxt:
            p,x=w[:L],w[L:]
            if any(p[-1:]): raise SystemExit('degree overflow')
            new+= [[0]+[p[j]*inv(j+1)%P for j in range(L-1)]+mul(A,x), [0]+p[:-1]+[a*y%P for a,y in zip(c,x)]]
    return out
print('columns (polynomials, dim F_k), k=0..6:',dims(A,c,[1]*n,6))
R=[[A[n-1-j][n-1-i] for j in range(n)] for i in range(n)]
print('rows                                  :',dims(R,[(1-x)%P for x in c[::-1]],b[::-1],6))
from functools import lru_cache
@lru_cache(None)
def forests(n,maxk):   # multisets of trees, total size n; trees ordered by (size,index)
    if n==0: return ((),)
    out=[]
    for k in range(min(n,maxk[0]),0,-1):
        ts=trees(k); hi=maxk[1] if k==maxk[0] else len(ts)-1
        for i in range(min(hi,len(ts)-1),-1,-1):
            for f in forests(n-k,(k,i)): out.append(((k,i),)+f)
    return tuple(out)
@lru_cache(None)
def trees(n): return forests(n-1,(n,10**9))
assert [len(trees(n)) for n in range(1,9)]==[1,1,2,4,9,20,48,115]
phi={};gam={}
for m in range(1,14):
    bad=0
    for i,t in enumerate(trees(m)):
        v=[1]*n; g=m
        for u in t:
            v=[x*y%P for x,y in zip(v,phi[u])]; g*=gam[u]
        gam[m,i]=g; phi[m,i]=mul(A,v) if m<13 else None; bad+= (g*sum(x*y for x,y in zip(b,v))-1)%P!=0
    print('order',m,'trees',len(trees(m)),'violated',bad)
