"""w=3 chain, branch A (T=psi p1 J, H=psi p0), with the marks of order K+1 at nodes of a rule that makes the evaluation at the reversed origin
one of the functionals <pi q .> (NOTES.md), and one further mark of order K at a free node.
python3 red3.py e K nstarts seed"""
import os,sys; sys.dont_write_bytecode=True
import numba, itertools
from rev2 import *
from red7 import bas,nz,hcut,TT,JJ,NB,GY,GW
@numba.njit(cache=False)
def res3(v,e,q,U0,mk,I):
    """v: d, free mark w, s1, s2, x_1..x_I; mk: marks of order K+1 (physical, without 0)"""
    d=v[0]; y=GY/d; W=GW/d*(1-d*y)*(1-d*y-v[1])
    for k in range(len(mk)): W=W*(1-d*y-mk[k])
    BY=np.empty((NB,len(y)))
    for k in range(len(y)): BY[:,k]=bas(y[k])
    BY[e+2:]=0; psi=np.empty((I+1,NB)); psi[I]=nz(BY@W)
    for k in range(I-1,-1,-1): W=W*(y-v[4+k]); psi[k]=nz(BY@W)
    T=nz(JJ.T@psi[1]); H=psi[0].copy(); H[e+1:]=0; Jq=nz(JJ@q); b=nz(TT@q-v[2]*q); r=np.empty(7)
    r[0]=T@Jq; r[1]=T@nz(JJ@Jq); r[2]=T@nz(JJ@b); r[3]=T@nz(TT@b-v[3]*b)
    L=hcut(hcut(hcut(U0,T),H),psi[1]); P2=nz(JJ.T@psi[2]); P3=nz(JJ.T@psi[3]); r[4]=L[0]@P2; r[5]=L[1]@P2; L=hcut(L,psi[2]); r[6]=L[0]@P3
    return r
@numba.njit(cache=False)
def lm3(v,lo,hi,e,q,U0,mk,I,itmax):
    lam=1e-2; r=res3(v,e,q,U0,mk,I); f=(r*r).sum(); n=len(v); J=np.empty((len(r),n))
    for it in range(itmax):
        for k in range(n): dv=1e-7*max(1.0,abs(v[k])); w=v.copy(); w[k]+=dv; J[:,k]=(res3(w,e,q,U0,mk,I)-r)/dv
        if not np.isfinite(J).all(): return v,1e9
        A=J@J.T; ok=False
        for _ in range(12):
            B=A.copy()
            for k in range(len(r)): B[k,k]+=lam*f**0.5+1e-18
            st=-J.T@np.linalg.solve(B,r); m=np.max(np.abs(st))
            if m>0.5: st*=0.5/m
            w=np.minimum(np.maximum(v+st,lo),hi); rw=res3(w,e,q,U0,mk,I); fw=(rw*rw).sum()
            if fw<f: ok=True; break
            lam=lam*6+1e-12
        if not ok: break
        good=fw<0.3*f; v=w; r=rw
        if good: lam*=0.1
        elif fw<0.9*f: lam*=0.5
        f=fw
        if f<1e-28: break
    return v,f**0.5
def setup3(e):
    U=seedU(RV[e][0],e+1); assert len(U[e-2])==1 and len(U[e])==5; return U[e-2][0].copy(),np.array(U[e])
def rule(e,K,par):
    """roots (other than 0) of P in P_{K+1}, P(0)=0, with int P f = f(1) for f in P_{e+1}. par: values of the free coefficients (K-e-1 of them)"""
    from numpy.polynomial import Legendre
    L=[Legendre.basis(k,domain=[0,1])*np.sqrt(2*k+1) for k in range(K+2)]; Pk=sum(l(1.0)*l for l in L[:e+2])
    for c,l in zip(par,L[e+3:]): Pk=Pk+c*l
    Pk=Pk-(Pk(0.0)/L[e+2](0.0))*L[e+2]; z=Pk.roots(); z=z[abs(z)>1e-9]; return np.sort(z[abs(z.imag)<1e-12].real)
if __name__=='__main__':
    e,K,ns,seed=map(int,sys.argv[1:5]); rng=np.random.default_rng(seed); q,U0=setup3(e); I=4 if K==7 else 5; nm=K+1-I-1; n=4+I; t0=time.time(); k=0; best=[]
    lo=np.full(n,-3.0); hi=np.full(n,4.0); lo[0]=.15; hi[0]=1.2; lo[1]=-1; hi[1]=2
    print("e",e,"K",K,"p",K+e+3,"stages",F0[K]+I+S0[RV[e][0]]+len(RV[e][1]),"marks of order K+1:",nm,"rule for par=0:",rule(e,K,[0.0]*(K-e-1)).round(5).tolist(),flush=True)
    for t in range(ns):
        par=rng.normal(size=K-e-1)*3; z=rule(e,K,par); z=z[(z>.02)&(z<1.5)]
        if len(z)<nm: continue
        mk=rng.choice(z,nm,replace=False); v=np.concatenate([[rng.uniform(.3,1),rng.uniform(0,1.1)],rng.uniform(-.2,1.5,2),rng.uniform(0,1.5,I)])
        try: v,f=lm3(v,lo,hi,e,q,U0,mk,I,300)
        except Exception: continue
        best.append(f)
        if f<1e-12:
            k+=1
            if k<40: print("sol %.0e"%f,"par",par.round(3).tolist(),"marks",mk.round(5).tolist(),"w",v[1].round(5),"d",v[0].round(5),"s",v[2:4].round(4).tolist(),"chain",v[4:].round(4).tolist(),flush=True)
            with open('tmp/red3_e%dK%d_%d.jsonl'%(e,K,seed),'a') as g: g.write(json.dumps(dict(e=e,K=K,I=I,par=par.tolist(),mk=mk.tolist(),v=v.tolist(),f=f))+'\n')
    print("done",ns,"solutions",k,"best",' '.join('%.0e'%x for x in np.sort(best)[:6]),"%.0fs"%(time.time()-t0))
