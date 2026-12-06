import numpy as np, itertools, sys
from fractions import Fraction
from scipy.optimize import least_squares
from numpy.polynomial import polynomial as Pl
def words(maxlen):
    for L in range(maxlen+1):
        for w in itertools.product('AC', repeat=L):
            # caterpillar word must make sense: polynomial nonzero? all fine
            yield w
def exact(w):
    p=np.array([1.0])
    for ch in reversed(w):
        if ch=='A': p=Pl.polyint(p)
        else: p=Pl.polymulx(p)
    return Pl.polyval(1.0,Pl.polyint(p))
def conds(p):
    out={}
    for w in words(p-1):
        # remove duplicates: words ending in C applied to 1 give 0 (c starts as A1). C·1 = c = A1 -> same tree; keep only words not ending in C
        if len(w)>0 and w[-1]=='C': continue
        out[w]=exact(w)
    return out
def run(p,s,starts,seed=0):
    cs=conds(p); ws=list(cs); ex=np.array([cs[w] for w in ws])
    idx=np.tril_indices(s,-1); nA=len(idx[0])
    def res(x):
        A=np.zeros((s,s)); A[idx]=x[:nA]; b=x[nA:]; c=A.sum(1)
        r=[]
        for w in ws:
            v=np.ones(s)
            for ch in reversed(w): v = A@v if ch=='A' else c*v
            r.append(b@v)
        return np.array(r)-ex
    rng=np.random.default_rng(seed); best=1e9
    for k in range(starts):
        x0=rng.normal(scale=0.5,size=nA+s)
        sol=least_squares(res,x0,method='trf',xtol=1e-15,ftol=1e-15,gtol=1e-15,max_nfev=20000)
        r=np.linalg.norm(sol.fun)
        if r<best: best=r; bx=np.abs(sol.x).max()
    return len(ws),(best,bx)
for p,s,n in [(5,5,200),(5,6,50),(6,6,200),(6,7,50),(7,8,100),(7,9,50)]:
    nc,b=run(p,s,n); print(f"p={p} s={s} conds={nc} best|r|={b[0]:.2e} max|x| at best={b[1]:.2e} bound ceil(3p/2)-2={-(-3*p//2)-2}",flush=True)
