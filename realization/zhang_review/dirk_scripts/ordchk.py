import sys, mpmath as mp
sys.path.insert(0,'.')
from ranks import load, trees
mp.mp.dps=30
A,b=load(sys.argv[1]); p=int(sys.argv[2]); n=len(A)
T=trees(p+1); Aphi={}; dens={}
def gam(k,t):
    if (k,t) in dens: return dens[(k,t)]
    g=k
    for ch in t: g*=gam(*ch)
    dens[(k,t)]=g; return g
for k in range(1,p+2):
    m=0
    for t in T[k]:
        v=[mp.mpf(1)]*n
        for ch in t: v=[x*y for x,y in zip(v,Aphi[ch])]
        Aphi[(k,t)]=[mp.fsum(A[i][j]*v[j] for j in range(n)) for i in range(n)]
        m=max(m,abs(mp.fsum(x*y for x,y in zip(b,v))-mp.mpf(1)/gam(k,t)))
    print('order',k,'max residual',mp.nstr(m,3))
