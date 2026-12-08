"""Dimensions of the forest spaces En_k (columns only) for k = 0..KMAX, first-nonzero positions (pivots),
and the smallest k with e_i in En_k for each stage i.  hilbert.py FILE STAGES KMAX
En_k: span of the stage values of all forests with at most k vertices (products of A-images), computed as
En_k = En_(k-1) + A En_(k-1) + sum_{1<=i<=k/2} En_i * En_(k-i)."""
import sys, mpmath as mp
mp.mp.dps=60
f,n,K=sys.argv[1],int(sys.argv[2]),int(sys.argv[3])
A=[[mp.mpf(0)]*n for _ in range(n)]; b=[mp.mpf(0)]*n
for l in open(f):
    t=l.split()
    if not t or t[0]=='#': continue
    if t[0]=='a': A[int(t[1])-1][int(t[2])-1]=mp.mpf(t[3])
    if t[0]=='b': b[int(t[1])-1]=mp.mpf(t[2])
tol=mp.mpf(10)**-25
def reduce_basis(B,V):
    """B: list of (pivot,vector) with vector[pivot]=1 and zeros before, kept reduced; add vectors V"""
    for v in V:
        v=list(v)
        m=max(abs(x) for x in v)
        if m<tol: continue
        v=[x/m for x in v]
        for p,w in B:
            if abs(v[p])>0: 
                k=v[p]; v=[x-k*y for x,y in zip(v,w)]
        m=max(abs(x) for x in v)
        if m<tol: continue
        # first position that is clearly nonzero
        p=next(i for i,x in enumerate(v) if abs(x)>tol)
        v=[mp.mpf(0)]*p+[x/v[p] for x in v[p:]]
        B.append((p,v)); B.sort()
    return B
def Amul(v): return [mp.fsum(A[i][j]*v[j] for j in range(i)) for i in range(n)]
E=[[(0,[mp.mpf(1)]*n)]]
for k in range(1,K+1):
    B=[(p,list(v)) for p,v in E[k-1]]
    new=[Amul(v) for p,v in E[k-1]]
    for i in range(1,k//2+1):
        for p,v in E[i]:
            for q,w in E[k-i]: new.append([x*y for x,y in zip(v,w)])
    B=reduce_basis(B,new); E.append(B)
    print('k',k,'dim',len(B),'new pivots',sorted(p+1 for p,v in B if p not in [q for q,w in E[k-1]]),flush=True)
    if len(B)==n: break
print('dims',[len(e) for e in E])
# degree of unit vectors: e_i in En_k iff rank does not grow
deg=[]
for i in range(n):
    e=[mp.mpf(0)]*n; e[i]=mp.mpf(1)
    for k,B in enumerate(E):
        v=list(e)
        for p,w in B:
            if abs(v[p])>0:
                c=v[p]; v=[x-c*y for x,y in zip(v,w)]
        if max(abs(x) for x in v)<mp.mpf(10)**-15: deg.append(k); break
    else: deg.append(None)
print('degree of the unit vector of each stage',deg)
print('zeros of b',[i+1 for i in range(n) if abs(b[i])<tol])
