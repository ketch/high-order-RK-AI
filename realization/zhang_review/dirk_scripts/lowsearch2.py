import numpy as np, sys, time
from scipy.optimize import least_squares
sys.path.insert(0,'.')
from ranks import trees
p=int(sys.argv[1]); s=int(sys.argv[2]); FREE=sys.argv[3]=="free"; a11=0.0 if FREE else float(sys.argv[3]); nstart=int(sys.argv[4]); seed=int(sys.argv[5]) if len(sys.argv)>5 else 0
T=trees(p); order=[(k,t) for k in range(1,p+1) for t in T[k]]
from math import factorial
dens={}
def gam(k,t):
    if (k,t) in dens: return dens[(k,t)]
    g=k
    for ch in t: g*=gam(*ch)
    dens[(k,t)]=g; return g
idx=[(i,j) for i in range(s) for j in range(i+1) if FREE or not (i==0 and j==0)]
def unpack(x):
    A=np.zeros((s,s)); A[0,0]=a11
    for v,(i,j) in zip(x[:len(idx)],idx): A[i,j]=v
    return A,x[len(idx):]
def res(x):
    A,b=unpack(x); Aphi={}; r=[]
    for (k,t) in order:
        v=np.ones(s)
        for ch in t: v=v*Aphi[ch]
        Aphi[(k,t)]=A@v
        r.append(b@v-1.0/gam(k,t))
    return np.array(r)
rng=np.random.default_rng(seed); best=None; t0=time.time(); found=0
for st in range(nstart):
    x0=rng.normal(scale=0.6,size=len(idx)+s)
    sol=least_squares(res,x0,method='lm',xtol=1e-15,ftol=1e-15,gtol=1e-15,max_nfev=int(sys.argv[6]) if len(sys.argv)>6 else 4000)
    n=np.linalg.norm(sol.fun)
    if best is None or n<best[0]: best=(n,sol.x)
    if n<1e-12:
        found+=1
        A,b=unpack(sol.x); c=A.sum(1)
        zr=[i+1 for i in range(s) if np.max(np.abs(A[i]))<1e-8]
        if found<=2: print('start',st,'res %.1e'%n,'c=',np.round(c,4),'diag=',np.round(np.diag(A),4),'zero rows',zr)
    if time.time()-t0>40: break
print('p=%d s=%d a11=%g: %d/%d starts converged, best res %.2e'%(p,s,a11,found,st+1,best[0]))
