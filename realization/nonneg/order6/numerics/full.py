# full tableau refinement from LP points: bounded least squares on all 37 conditions with pattern
import numpy as np, itertools
from scipy.optimize import least_squares
from functools import lru_cache
def trees(n):
    T={1:[()]}
    for m in range(2,n+1):
        S=set()
        def rec(rem,mx,cur):
            if rem==0: S.add(tuple(sorted(cur))); return
            for k in range(1,rem+1):
                for t in T[k]: 
                    if not cur or (size(t),t)>=(size(cur[-1]),cur[-1]): rec(rem-k,k,cur+[t])
        rec(m-1,m-1,[]); T[m]=sorted(S)
    return T
def size(t): return 1+sum(size(c) for c in t)
def gam(t): 
    g=size(t)
    for c in t: g*=gam(c)
    return g
TT=trees(6); ALL=[t for m in range(1,7) for t in TT[m]]; assert [len(TT[m]) for m in range(1,7)]==[1,1,2,4,9,20]
def resid(A,b):
    P={}
    def phi(t):
        if t not in P:
            v=np.ones(len(b),dtype=A.dtype)
            for c in t: v=v*(A@phi(c))
            P[t]=v
        return P[t]
    return np.array([gam(t)*(b@phi(t))-1 for t in ALL])
def refine(A,b,maskA,maskb,nfev=300,lo=0.):
    ia=np.argwhere(maskA); ib=np.flatnonzero(maskb); s=len(b)
    def unp(x):
        AA=np.zeros((s,s),dtype=x.dtype); AA[ia[:,0],ia[:,1]]=x[:len(ia)]; bb=np.zeros(s,dtype=x.dtype); bb[ib]=x[len(ia):]; return AA,bb
    f=lambda x: resid(*unp(x))
    def J(x):
        n=len(x); R=np.zeros((37,n))
        for k in range(n): z=x.astype(complex); z[k]+=1e-30j; R[:,k]=f(z).imag/1e-30
        return R
    x0=np.r_[A[ia[:,0],ia[:,1]],b[ib]]; x0=np.maximum(x0,1e-6)
    r=least_squares(f,x0,J,bounds=(0,np.inf),method='trf',max_nfev=nfev,xtol=1e-15,ftol=1e-15,gtol=1e-15,x_scale='jac')
    AA,bb=unp(r.x); return np.abs(r.fun).max(),AA,bb
