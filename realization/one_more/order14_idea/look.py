"""Supports, pivots and last positions of the spaces F_k, En_k, hat-F_k for a stored method.  look.py FILE STAGES KMAX"""
import sys, mpmath as mp
from nlspace import *
mp.mp.dps=90
f,n,K=sys.argv[1],int(sys.argv[2]),int(sys.argv[3])
A=[[mp.mpf(0)]*n for _ in range(n)]; b=[mp.mpf(0)]*n
for l in open(f):
    t=l.split()
    if not t or t[0]=='#': continue
    if t[0]=='a': A[int(t[1])-1][int(t[2])-1]=mp.mpf(t[3])
    if t[0]=='b': b[int(t[1])-1]=mp.mpf(t[2])
c=[mp.fsum(r) for r in A]; F=Field(0); z=lambda x:abs(x)<mp.mpf(10)**-30
print('c',[mp.nstr(x,6) for x in c])
print('b',[mp.nstr(x,4) for x in b])
print('zeros of b',[i+1 for i in range(n) if z(b[i])])
d=[mp.fdot(A[i],c)-c[i]**2/2 for i in range(n)]; u=[mp.fdot(A[i],d) for i in range(n)]
print('supp d',[i+1 for i in range(n) if not z(d[i])],'supp u',[i+1 for i in range(n) if not z(u[i])])
for j in range(n):
    print('column',j+1,'of A: last nonzero row',max([i+1 for i in range(n) if not z(A[i][j])] or [0]), ' nonzeros',sum(not z(A[i][j]) for i in range(n)))
def piv(V,m):
    """first-nonzero positions of the span (columns restricted to the first m entries)"""
    V=[list(v[:m]) for v in V]; P=[]
    for j in range(m):
        cand=[v for v in V if not z(v[j])]
        if not cand: continue
        v=max(cand,key=lambda v:abs(v[j])); P.append(j+1); V=[w for w in V if w is not v]
        V=[[x-w[j]/v[j]*y for x,y in zip(w,v)] for w in V]
        V=[[x/max(mp.mpf(1),max(map(abs,w))) for x in w] for w in V]
    return P
def last(V,m): return sorted(m+1-p for p in piv([list(reversed(v[:m])) for v in V],m))
for forests in (False,True):
    E=spaces(F,A,c,K,forests); FF=[defects(F,e,n) for e in E]
    print('forests' if forests else 'words','dim E',[len(e) for e in E],'dim F',[len(x) for x in FF])
    for k in range(2,K+1): print('  k',k,'Piv F',piv(FF[k],n),'Last F',last(FF[k],n))
    print('  Last E_K',last(E[K],n))
