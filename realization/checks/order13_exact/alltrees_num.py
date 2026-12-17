# own all-tree residual check (supervisor), mpmath; trees as canonical nested tuples built by adding children
import sys, mpmath as mp
mp.mp.dps=140
s=int(sys.argv[3]) if len(sys.argv)>3 else 19; A=[[mp.mpf(0)]*s for _ in range(s)]; b=[mp.mpf(0)]*s
for L in open(sys.argv[1]):
    t=L.split()
    if not t or t[0].startswith('#'): continue
    if t[0]=='a': A[int(t[1])-1][int(t[2])-1]=mp.mpf(t[3])
    elif t[0]=='b': b[int(t[1])-1]=mp.mpf(t[2])
P=int(sys.argv[2])
# rooted trees of n nodes: a tree = sorted tuple of child trees; generate by forests
from functools import lru_cache
@lru_cache(None)
def trees(n):
    return tuple(sorted(set(tuple(sorted(f)) for f in forests(n-1))))
@lru_cache(None)
def forests(n):
    if n==0: return ((),)
    out=set()
    for k in range(1,n+1):
        for t in trees(k):
            for f in forests(n-k): out.add(tuple(sorted(f+(t,))))
    return tuple(out)
memo={}
def phi(t):
    if t in memo: return memo[t]
    v=[mp.mpf(1)]*s
    for c in t:
        w=phi(c); Aw=[mp.fsum(A[i][j]*w[j] for j in range(i)) for i in range(s)]
        v=[x*y for x,y in zip(v,Aw)]
    memo[t]=v; return v
def size(t): return 1+sum(size(c) for c in t)
def gamma(t): 
    g=size(t)
    for c in t: g*=gamma(c)
    return g
tot=0; worst={}
for n in range(1,P+1):
    ts=trees(n); tot+=len(ts); m=0
    for t in ts:
        r=abs(mp.fsum(x*y for x,y in zip(b,phi(t)))-mp.mpf(1)/gamma(t)); m=max(m,r)
    worst[n]=m; print(n,len(ts),mp.nstr(m,3),flush=True)
print('total trees',tot)
