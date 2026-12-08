"""Six nonlinear equations by damped Newton (natural monotonicity test, invariant under row scaling).  nw6.py INDEX SEED SECONDS OUT [planted]"""
import sys,time
from search6 import *
@njit
def raw(p,L,x,t,w,out):
    """the ten numbers r_a.(T_i/eta), a = 1',9',11',12',13' (functionals independent of the hidden parameters)"""
    residual(p,L[0],L[1],L[2],L[3],x,t,w); m=0
    for i in range(2):
        for a in (0,1,3,4,5): out[m]=w[6*i+a]; m+=1
@njit
def fun(p,L,x,t,U,tar,w,q): raw(p,L,x,t,w,q); return U@q-tar
@njit
def jac(p,L,x,t,U,w,q,tar):
    J=np.empty((6,6))
    for j in range(6):
        s=abs(p[j])+.1; h=1e-6*s; a=p.copy(); a[j]+=h; b=p.copy(); b[j]-=h; J[:,j]=(fun(a,L,x,t,U,tar,w,q)-fun(b,L,x,t,U,tar,w,q))/(2e-6)
    return J
@njit
def newton(p,L,x,t,U,tar,maxit):
    """returns p, size of the last Newton step (relative), iterations"""
    w=np.empty(24); q=np.empty(10); la=.2; r=fun(p,L,x,t,U,tar,w,q); nst=1e9
    for it in range(maxit):
        J=jac(p,L,x,t,U,w,q,tar)
        if not np.all(np.isfinite(J)): return p,1e9,it
        Ji=np.linalg.inv(J); s=-Ji@r; nst=np.sqrt(np.sum(s*s))
        if nst<1e-9: return p,nst,it
        la=min(1.,min(la*3,1.5/nst)); ok=False
        while la>1e-3*min(1.,1/nst):
            n=p+la*s*(np.abs(p)+.1)
            if not bad(n,L[1]):
                rn=fun(n,L,x,t,U,tar,w,q)
                if np.all(np.isfinite(rn)):
                    sb=-Ji@rn
                    if np.sqrt(np.sum(sb*sb))<(1-la/4)*nst: ok=True; break
            la/=2
        if not ok: return p,nst,it
        p=n; r=rn
    return p,nst,maxit
def basis(L,x,t,rng):
    w=np.empty(24); q=np.empty(10); N=[]
    for _ in range(60): raw(sample(rng,L[1]),L,x,t,w,q); N.append(q/np.linalg.norm(q))
    N=np.array(N); N=N[np.all(np.isfinite(N),axis=1)]; sc=np.median(abs(N),axis=0); u,s,v=np.linalg.svd(N/sc); return v[:6]/sc,s
if __name__=='__main__':
    ix,seed,T=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]); Z=np.load('linsol.npy'); z=Z[ix]; L=z[:4].copy(); x=z[4:10].copy(); t=z[10:22].reshape(2,6).copy(); rng=np.random.default_rng(seed); np.seterr(all='ignore')
    U,s=basis(L,x,t,rng); print('index',ix,'singular values of the ten numbers',np.array2string(s,precision=1)); U=np.ascontiguousarray(U); w=np.empty(24); q=np.empty(10); tar=np.zeros(6); pl=len(sys.argv)>5; t0=time.time(); n=ns=npl=0; best=[]
    while time.time()-t0<T:
        if pl: p0=sample(rng,L[1]); raw(p0,L,x,t,w,q); tar=U@q; npl+=1
        for _ in range(3000 if pl else 10**9):
            if time.time()-t0>T: break
            n+=1
            try: p,f,it=newton(sample(rng,L[1]),L,x,t,U,tar,200)
            except Exception: continue
            if f<1e-7:
                ns+=1
                if pl: break
                s='SOL ix %d step %.1e p %s'%(ix,f,' '.join('%.16g'%a for a in p)); print(s,flush=True); open(sys.argv[4],'a').write(s+'\n')
    print('index',ix,'seed',seed,'starts',n,'solutions',ns,'planted problems %d'%npl if pl else '','time %.0f'%(time.time()-t0),flush=True)
