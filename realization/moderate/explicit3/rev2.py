"""Reversed part with a chain, in an orthonormal Legendre basis on [0,R] (better conditioned than rev.py).
python3 rev2.py K e nstarts seed  ; residual() is also used by the refinement"""
import numpy as np, sys, json, time, os
from scipy.optimize import least_squares
from numpy.polynomial import legendre as Lg
from marks import MARKS                                   # forward marks (normalized), by K
RV={4:(4,[4]),5:(4,[4,5,5]),6:(6,[5,6,6]),7:(6,[5,6,6,7,7,7]),8:(8,[6,7,7,8,8,8]),9:(10,[7,8,8,9,9,9]),10:(12,[8,9,9,10,10,10])}; S0={4:5,6:8,8:12,10:16,12:20}; F0={6:14,7:18,8:22,9:26,10:30}
N=14; R=1.2
nd,wt=Lg.leggauss(20); ND=(nd+1)*R/2; WT=wt*R/2
SQ=np.sqrt((2*np.arange(N+1)+1)/R)[:,None]
def basis(x):
    """values of the orthonormal polynomials 0..N at x; rows = degree"""
    y=2*np.atleast_1d(x)/R-1; b=np.empty((N+1,len(y))); b[0]=1; b[1]=y
    for k in range(1,N): b[k+1]=((2*k+1)*y*b[k]-k*b[k-1])/(k+1)
    return b*SQ
B=basis(ND)
# matrices of t and J on coefficient vectors: (M u)_k = <phi_k, op u>
TM=(B*WT*ND)@B.T
def Jmat():
    M=np.zeros((N+1,N+1))
    for j in range(N+1):
        c=np.zeros(N+1); c[j]=np.sqrt((2*j+1)/R); i=Lg.legint(c,lbnd=-1)*R/2; v=Lg.legval(2*ND/R-1,i); M[:,j]=(B*WT)@v
    return M
JM=Jmat(); JM[abs(JM)<1e-14]=0; TM[abs(TM)<1e-14]=0
def Ev(x): return basis(x)[:,0]
x1,w1=Lg.leggauss(20); x01=(x1+1)/2; w01=w1/2; B01=basis(x01)
def mu(i): return B01@(w01*x01**i)
def nrm(u): return u/np.linalg.norm(u)
def nullP(F,j):
    """polynomials of degree <= j killed by the functionals F; as full vectors"""
    M=np.array([f[:j+1] for f in F]); V=np.linalg.svd(M)[2][len(F):]; out=np.zeros((len(V),N+1)); out[:,:j+1]=V; return list(out)
_c={}
def seedU(q,jmax):
    if (q,jmax) not in _c: _c[q,jmax]=seedU_(q,jmax)
    return {j:list(u) for j,u in _c[q,jmax].items()}
def seedU_(q,jmax):
    U={}
    for j in range(jmax+1):
        f=[Ev(0.0)]+([Ev(1.0)] if j<=q else [])+[mu(i) for i in range(q-j)]; U[j]=nullP(f,j) if len(f)<j+1 else []
    return U
def cut(L,f):
    if not L: return []
    v=np.array([f@u for u in L]); p=int(np.argmax(abs(v)))
    if len(L)==1: return []
    # orthonormal basis of the kernel: Householder in the coefficient space
    c=v/np.linalg.norm(v); s=1.0 if c[p]>=0 else -1.0; h=c.copy(); h[p]+=s; b2=2/(h@h); A=np.array(L); hA=h@A; return [A[k]-b2*h[k]*hA for k in range(len(L)) if k!=p]
Gd=np.random.default_rng(777).normal(size=(12,5,N+1))
def free_stages(U,ords,v,i=0):
    info=[]
    for k,H in enumerate(ords):
        L=U[H-1]; m=len(U[H])-2*len(L); x=0.4
        if L: x=v[i]; i+=1
        g=Gd[k,0].copy()
        for a in range(m-1): g=g+v[i]*Gd[k,a+1]; i+=1
        g=g.copy(); g[H+1:]=0
        if L:
            A=np.array(L); S=np.concatenate([A@JM.T,A@TM.T-x*A]); Q,_=np.linalg.qr(S.T); g=g-Q@(Q.T@g)
        g=nrm(g); info.append((H,float(x),g))
        for j in U:
            if j<=H: U[j]=cut(U[j],g)
    return i,info
def nfree(q,ords,jmax):
    U={j:len(u) for j,u in seedU(q,jmax).items()}; n=0
    for H in ords:
        n+=(1 if U[H-1] else 0)+U[H]-2*U[H-1]-1
        for j in U:
            if j<=H: U[j]=max(0,U[j]-1)
    return n,U
def residual(v,e,mk,I,detail=False):
    """v = a, d, free stages, chain nodes. mk: normalized forward marks without 0"""
    a,d=v[:2]; q,ords=RV[e]; U=seedU(q,e+1); i,info=free_stages(U,ords,v,2); xs=v[i:i+I]
    y,w=GLQ; y=y/d; w=w/d; W=w*(1-d*y)
    for m in mk: W=W*(1-d*y-a*m)
    BY=basis(y)[:e+2]; MP=[nrm(BY@W)]
    for x in xs[::-1]: W=W*(y-x); MP.insert(0,nrm(BY@W))
    r=[]; L=U[e]
    for u in L: r.append(MP[0][:e+1]@u[:e+1])
    for k in range(1,I+1):
        for u in L: r.append(MP[k]@(JM@u)[:e+2])
        L=cut(L,np.concatenate([MP[k],np.zeros(N-1-e)]))
    if detail: return dict(a=float(a),d=float(d),rev=[(H,round(x,4)) for H,x,_ in info],chain=[float(x) for x in xs],left=len(L))
    return np.array(r)
g0,g1=Lg.leggauss(24); GLQ=((g0+1)/2,g1/2)
if __name__=='__main__':
    K,e,ns,seed=map(int,sys.argv[1:5]); rng=np.random.default_rng(seed); q,o=RV[e]; n2,_=nfree(q,o,e+1); fm=3 if K==9 else 0; sol=MARKS[K] if not fm else [[1.0,.2,.5,.75]]; I=K+2-1-len(sol[0]); n=2+n2+I+fm
    fun=residual if not fm else (lambda v,e,mk,I,detail=False: residual(v[:-3],e,[1.0]+list(v[-3:]),I,detail))
    print("K",K,"e",e,"p",K+e+3,"I",I,"stages",F0[K]+I+S0[q]+len(o),"unknowns",n,flush=True); best=[]; t0=time.time(); lo=np.full(n,-4.0); hi=np.full(n,5.0); lo[:2]=.15; hi[:2]=1.0
    for t in range(ns):
        mk=sol[rng.integers(len(sol))]; v=np.concatenate([rng.uniform(.3,.95,2),rng.uniform(-.5,1.5,n2),rng.uniform(0,1.5,I),np.sort(rng.uniform(.1,.95,fm))])
        hi[-3:]=1.6 if fm else hi[-3:]
        try: s=least_squares(fun,v,args=(e,mk,I),bounds=(lo,hi),max_nfev=200,xtol=1e-14,ftol=1e-14,gtol=1e-15)
        except (np.linalg.LinAlgError,ValueError): continue
        res=np.sqrt(2*s.cost); best.append(res)
        if res<1e-10:
            J=np.linalg.svd(s.jac,compute_uv=False); D=fun(s.x,e,mk,I,True); print("res %.1e sv %.1e..%.1e eqs %d"%(res,J[0],J[-1],len(s.fun)),np.round(mk,4).tolist(),np.round(s.x,4).tolist(),D['left'],flush=True)
            with open('tmp/rev2_K%de%d_s%d.jsonl'%(K,e,seed),'a') as f: f.write(json.dumps(dict(K=K,e=e,I=I,mk=list(mk) if not fm else [1.0]+s.x[-3:].tolist(),v=s.x[:n-fm].tolist(),res=res,svmin=J[-1]))+'\n')
    print("best",' '.join('%.1e'%x for x in np.sort(best)[:15]),"time",time.time()-t0)
