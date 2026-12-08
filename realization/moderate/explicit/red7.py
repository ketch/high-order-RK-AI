"""w=4 chain equations in explicit form (NOTES.md). Reversed part: seed q0, stages S (order e-2), T6,H6 (e-1), T1,T2,T3 (e), chain of I stages (e+1).
The plane of T1,T2,T3 is span(psi p0, psi p1 J, psi p2 J + zeta psi p1).  e=7 (seed 6), 8 (seed 8), 9 (seed 10).
python3 red7.py e K nstarts seed   (K=7,8: marks from marks.py; K=9: three free marks)"""
import os,sys; sys.dont_write_bytecode=True
import numba
from rev2 import *
TT=np.ascontiguousarray(TM); JJ=np.ascontiguousarray(JM); NB=N+1; GY,GW=GLQ; SQ1=SQ[:,0].copy()
@numba.njit(cache=False)
def bas(x):
    y=2*x/R-1; b=np.empty(NB); b[0]=1; b[1]=y
    for k in range(1,NB-1): b[k+1]=((2*k+1)*y*b[k]-k*b[k-1])/(k+1)
    return b*SQ1
@numba.njit(cache=False)
def nz(u): return u/np.sqrt((u*u).sum())
@numba.njit(cache=False)
def hcut(L,f):
    v=L@f; n=len(v); c=v/np.sqrt((v*v).sum()); p=np.argmax(np.abs(c)); s=1.0 if c[p]>=0 else -1.0; h=c.copy(); h[p]+=s; b2=2/(h@h); hA=h@L; out=np.empty((n-1,L.shape[1])); i=0
    for k in range(n):
        if k!=p: out[i]=L[k]-b2*h[k]*hA; i+=1
    return out
@numba.njit(cache=False)
def res(v,e,q,U0,mk0,nm,I,fm):
    """v: a,d,x_1..x_I, s1..s6, h, zeta, c (3 direction parameters), free marks"""
    a=v[0]; d=v[1]; xs=v[2:2+I]; s=v[2+I:8+I]; h=v[8+I]; zeta=v[9+I]; c=v[10+I:13+I]; mk=v[13+I:13+I+fm] if fm else mk0
    y=GY/d; W=GW/d*(1-d*y); n=e+2
    W=W*(1-d*y-a)
    for k in range(len(mk)): W=W*(1-d*y-a*mk[k])
    BY=np.empty((NB,len(y)))
    for k in range(len(y)): BY[:,k]=bas(y[k])
    BY[n:]=0
    psi=np.empty((I+1,NB)); psi[I]=nz(BY@W)
    for k in range(I-1,-1,-1): W=W*(y-xs[k]); psi[k]=nz(BY@W)
    # functionals on degree <= e: psi p0, psi p1 J, psi p2 J + zeta psi p1
    P0=psi[0].copy(); P1=nz(JJ.T@psi[1]); z2=JJ.T@psi[2]; P2=z2/np.sqrt((z2*z2).sum())+zeta*psi[1]; P0[e+1:]=0; P1[e+1:]=0; P2[e+1:]=0
    T1=P2+c[0]*P1+c[1]*P0; T2=P1+c[2]*P0; T3=P0; T1=nz(T1)
    r=np.empty(15); i=0
    Jq=nz(JJ@q); b=TT@q-s[0]*q; E=np.empty((3,NB)); E[0]=nz(JJ@Jq); E[1]=nz(TT@Jq-s[2]*Jq); E[2]=nz(TT@b-s[1]*b+h*Jq)
    # T1(J E1) = T1((t-s3)J^2 q) - T1(J^3 q) = (s4-s3) T1(E0) given the other equations; s3=s4 is not admissible, so T1(E0)=0 is used
    for k in range(3): r[i]=T1@(JJ@E[k]) if k!=1 else T1@E[0]; r[i+1]=T1@(TT@E[k]-s[3]*E[k]); i+=2
    t=E@T1; Q=hcut(E,T1); Q[0]=nz(Q[0]); Q[1]=nz(Q[1])
    for k in range(2): r[i]=T2@(JJ@Q[k]); r[i+1]=T2@(TT@Q[k]-s[4]*Q[k]); i+=2
    u=hcut(Q,T2)[0]; u=nz(u); r[i]=T3@(JJ@u); r[i+1]=T3@(TT@u-s[5]*u); i+=2
    L=hcut(hcut(hcut(U0,P0),P1),P2); L=hcut(hcut(L,psi[1]),psi[2]); P3=nz(JJ.T@psi[3]); P4=nz(JJ.T@psi[4])
    r[i]=L[0]@P3; r[i+1]=L[1]@P3; L=hcut(L,psi[3]); r[i+2]=L[0]@P4
    return r
@numba.njit(cache=False)
def lm(v,lo,hi,e,q,U0,mk0,nm,I,fm,itmax):
    lam=1e-2; r=res(v,e,q,U0,mk0,nm,I,fm); f=(r*r).sum(); n=len(v); J=np.empty((len(r),n))
    for it in range(itmax):
        for k in range(n):
            dv=1e-7*max(1.0,abs(v[k])); w=v.copy(); w[k]+=dv; J[:,k]=(res(w,e,q,U0,mk0,nm,I,fm)-r)/dv
        if not np.isfinite(J).all(): return v,1e9
        A=J@J.T; ok=False                                   # fewer equations than unknowns: step = -J^T (J J^T + lam)^-1 r
        for _ in range(12):
            B=A.copy()
            for k in range(len(r)): B[k,k]+=lam*f**0.5+1e-18
            st=-J.T@np.linalg.solve(B,r); m=np.max(np.abs(st))
            if m>0.5: st*=0.5/m
            w=np.minimum(np.maximum(v+st,lo),hi); rw=res(w,e,q,U0,mk0,nm,I,fm); fw=(rw*rw).sum()
            if fw<f: ok=True; break
            lam=lam*6+1e-12
        if not ok: break
        better=fw<0.3*f; v=w; r=rw
        if better: lam*=0.1
        elif fw<0.9*f: lam*=0.5
        f=fw
        if f<1e-27: break
    return v,f**0.5
def setup(e):
    q0=RV[e][0]; U=seedU(q0,e+1); q=U[e-3][0]; assert len(U[e-3])==1 and len(U[e])==7; return q.copy(),np.array(U[e])
if __name__=='__main__':
    e,K,ns,seed=map(int,sys.argv[1:5]); rng=np.random.default_rng(seed); q,U0=setup(e); fm=3 if K==9 else 0; sol=[m[1:] for m in MARKS[K]] if not fm else [[.2,.5,.8]]; I=K+1-(len(sol[0])+1); n=13+I+fm
    lo=np.full(n,-8.0); hi=np.full(n,8.0); lo[:2]=.1; hi[:2]=1.2; t0=time.time(); best=[]; k=0
    print("e",e,"K",K,"p",K+e+3,"stages",F0[K]+I+S0[RV[e][0]]+6,"I",I,"unknowns",n,"equations 15",flush=True)
    for t in range(ns):
        mk=np.array(sol[rng.integers(len(sol))]); v=np.concatenate([rng.uniform(.25,.95,2),rng.uniform(-.1,1.6,I),rng.uniform(-.3,1.6,6),rng.normal(size=5),np.sort(rng.uniform(.1,.95,fm))])
        try: v,f=lm(v,lo,hi,e,q,U0,mk,0,I,fm,300)
        except Exception as x: continue
        best.append(f)
        if f<1e-12:
            k+=1; print("sol %.0e"%f,"marks",mk.tolist() if not fm else v[-3:].round(5).tolist(),"a,d",v[:2].round(5).tolist(),"chain",v[2:2+I].round(4).tolist(),"s",v[2+I:8+I].round(4).tolist(),"h,zeta,c",v[8+I:13+I].round(4).tolist(),flush=True)
            with open('tmp/red7_e%dK%d_%d.jsonl'%(e,K,seed),'a') as g: g.write(json.dumps(dict(e=e,K=K,I=I,mk=mk.tolist() if not fm else v[-3:].tolist(),v=v[:13+I].tolist(),f=f))+'\n')
        if (t+1)%500==0: print(t+1,"starts, solutions",k,"best",' '.join('%.0e'%x for x in np.sort(best)[:6]),"%.0fs"%(time.time()-t0),flush=True)
    print("done",ns,"solutions",k,"best",' '.join('%.0e'%x for x in np.sort(best)[:10]),"%.0fs"%(time.time()-t0))
