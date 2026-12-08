"""Six nonlinear equations, double precision.  search6.py INDEX SEED SECONDS OUT [planted]   (INDEX: linear solution in linsol.npy)"""
import sys,time
from rh import *
@njit
def ratio(p,L,x,t,w,out):
    residual(p,L[0],L[1],L[2],L[3],x,t,w)
    for k in range(12): out[k]=w[k]/w[12+k]
@njit
def bad(p,de):
    a=np.array([0.,p[0],p[1],1.,p[2],partner(p[2],de),p[3],partner(p[3],de),p[4],partner(p[4],de)])
    if not np.all(np.isfinite(a)) or np.max(np.abs(a))>60: return True
    if abs(1-p[5])<1e-3 or abs(p[5])>200: return True
    for i in range(10):
        for j in range(i):
            if abs(a[i]-a[j])<1e-3: return True
    return abs(p[0]-.5)<1e-4
@njit
def lm(p,L,x,t,tar,maxit,tol):
    w=np.empty(24); r=np.empty(12); r2=np.empty(12); J=np.empty((12,6)); ratio(p,L,x,t,w,r); r-=tar; f=np.sum(r*r); la=1e-2
    for it in range(maxit):
        for j in range(6):
            h=1e-7*(abs(p[j])+.1); a=p.copy(); a[j]+=h; ratio(a,L,x,t,w,r2); b=p.copy(); b[j]-=h; q=np.empty(12); ratio(b,L,x,t,w,q); J[:,j]=(r2-q)/(2*h)*(abs(p[j])+.1)
        if not np.all(np.isfinite(J)): return p,1e9,it
        H=J.T@J; g=J.T@r; ok=False
        for _ in range(10):
            M=H.copy()
            for j in range(6): M[j,j]+=la*(H[j,j]+1e-10)
            s=-np.linalg.solve(M,g)
            m=np.max(np.abs(s)); s=s/max(1.,m/.4); n=p.copy()
            for j in range(6): n[j]+=s[j]*(abs(p[j])+.1)
            if not bad(n,L[1]):
                ratio(n,L,x,t,w,r2); r2-=tar; fn=np.sum(r2*r2)
                if fn<f: ok=True; break
            la=max(la*5,1e-12)
        if not ok: break
        rel=(f-fn)/f; p=n; r=r2.copy(); f=fn; la=max(la/8,1e-13)
        if f<tol: break
        if it>40 and f>1e-3: break
        if it>15 and rel<1e-5: break
    return p,f,it
def sample(rng,de):
    while 1:
        p=np.empty(6)
        for j in range(5): p[j]=rng.uniform(-.2,1.5) if rng.random()<.7 else rng.standard_cauchy()*.7+.5
        p[5]=rng.standard_cauchy()*.7
        if not bad(p,de): return p
if __name__=='__main__':
    ix,seed,T=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]); Z=np.load('linsol.npy'); z=Z[ix]; L=z[:4].copy(); x=z[4:10].copy(); t=z[10:22].reshape(2,6).copy(); rng=np.random.default_rng(seed); w=np.empty(24); tar=np.zeros(12); pl=len(sys.argv)>5; F=[]; t0=time.time(); n=0; ns=0; np.seterr(all='ignore')
    while time.time()-t0<T:
        if pl: p0=sample(rng,L[1]); ratio(p0,L,x,t,w,tar)
        for _ in range(200 if pl else 10**9):
            if time.time()-t0>T: break
            n+=1
            try: p,f,it=lm(sample(rng,L[1]),L,x,t,tar,150,1e-22)
            except Exception: continue
            F.append(f)
            if f<1e-16:
                ns+=1
                if pl: break
                s='SOL ix %d f %.1e p %s'%(ix,f,' '.join('%.16g'%a for a in p)); print(s,flush=True); open(sys.argv[4],'a').write(s+'\n')
    F=np.array(F); print('index',ix,'seed',seed,'starts',n,'solutions',ns,'planted' if pl else '','quantiles of f',np.quantile(F,[0,.001,.01,.1,.5]),'time %.0f'%(time.time()-t0),flush=True)
