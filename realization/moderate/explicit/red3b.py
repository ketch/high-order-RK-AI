"""p=15, 30 stages: e=5, K=7, marks 0,m1,m2,m3 of order 8, w of order 7, chain of 4. Unknowns d,w,alpha,m1,m2,m3,x1..x4.
(m_i are zeros of P = K_6(.,1)+alpha L_8+beta L_7, P(0)=0, int_0^1 P f = f(1) on P_6.) Branch 0: T=psi p1 J, H=psi p0 (x1 is free); branch 1: T=psi p0, H=psi p1 J.
python3 red3b.py branch nstarts seed"""
import os,sys; sys.dont_write_bytecode=True
import numba
from rev2 import *
from red7 import bas,nz,hcut,TT,JJ,NB,GY,GW
SL=np.sqrt(2*np.arange(12)+1.0)
@numba.njit(cache=False)
def leg(x,n):
    y=2*x-1; b=np.empty(n); b[0]=1; b[1]=y
    for k in range(1,n-1): b[k+1]=((2*k+1)*y*b[k]-k*b[k-1])/(k+1)
    return b*SL[:n]
@numba.njit(cache=False)
def res(v,br,q,U0):
    e=5; I=4; d=v[0]; r=np.empty(9+br); l0=leg(0.0,9)
    c=np.empty(9); c[:7]=SL[:7]; c[8]=v[2]; c[7]=-((c[:7]@l0[:7])+c[8]*l0[8])/l0[7]
    for k in range(3): r[k]=(c@leg(v[3+k],9))/10/v[3+k]
    for k in range(3):
        for j in range(k): r[k]/=(v[3+k]-v[3+j])                      # excludes equal marks
    y=GY/d; W=GW/d*(1-d*y)*(1-d*y-v[1])
    for k in range(3): W=W*(1-d*y-v[3+k])
    BY=np.empty((NB,len(y)))
    for k in range(len(y)): BY[:,k]=bas(y[k])
    BY[e+2:]=0; psi=np.empty((I+1,NB)); psi[I]=nz(BY@W)
    for k in range(I-1,-1,-1): W=W*(y-v[6+k]); psi[k]=nz(BY@W)
    P1=nz(JJ.T@psi[1]); P0=psi[0].copy(); P0[e+1:]=0; T=P1 if br==0 else nz(P0); Jq=nz(JJ@q); JJq=nz(JJ@Jq); tq=nz(JJ@(TT@q))
    r[3]=T@Jq; r[4]=T@JJq; r[5]=T@tq; i=6
    if br==1: r[6]=P1@JJq; i=7
    L=hcut(hcut(hcut(U0,P1),P0),psi[1]); P2=nz(JJ.T@psi[2]); P3=nz(JJ.T@psi[3]); r[i]=L[0]@P2; r[i+1]=L[1]@P2; L=hcut(L,psi[2]); r[i+2]=L[0]@P3
    return r
@numba.njit(cache=False)
def lm(v,br,q,U0,itmax):
    lam=1e-2; r=res(v,br,q,U0); f=(r*r).sum(); n=len(v); J=np.empty((len(r),n))
    for it in range(itmax):
        for k in range(n): dv=1e-7*max(1.0,abs(v[k])); w=v.copy(); w[k]+=dv; J[:,k]=(res(w,br,q,U0)-r)/dv
        if not np.isfinite(J).all(): return v,1e9
        A=J.T@J; g=J.T@r; ok=False
        for _ in range(12):
            B=A.copy()
            for k in range(n): B[k,k]+=lam*f**0.5*(1e-3+A[k,k])+1e-18
            st=-np.linalg.solve(B,g); m=np.max(np.abs(st))
            if m>0.4: st*=0.4/m
            w=v+st; w[0]=min(max(w[0],.1),1.3); rw=res(w,br,q,U0); fw=(rw*rw).sum()
            if fw<f: ok=True; break
            lam=lam*6+1e-12
        if not ok: break
        good=fw<0.3*f; v=w; r=rw
        if good: lam*=0.1
        elif fw<0.9*f: lam*=0.5
        f=fw
        if f<1e-27: break
    return v,f**0.5
if __name__=='__main__':
    br,ns,seed=map(int,sys.argv[1:4]); rng=np.random.default_rng(seed); U=seedU(4,6); q=U[3][0].copy(); U0=np.array(U[5]); assert len(U[3])==1; t0=time.time(); k=0; best=[]
    print("e 5 K 7 p 15 stages",18+4+8,"dim U(5)",len(U0),"branch",br)
    for t in range(ns):
        v=np.concatenate([[rng.uniform(.3,1.1),rng.uniform(0,1.1),rng.normal()*4],rng.uniform(.03,1.0,3),rng.uniform(0,1.5,4)])
        try: v,f=lm(v,br,q,U0,300)
        except Exception: continue
        best.append(f)
        if f<1e-11 and abs(v).max()<50:
            k+=1
            if k<30: print("sol %.0e"%f,"d",v[0].round(5),"w",v[1].round(5),"alpha",v[2].round(4),"marks",v[3:6].round(5).tolist(),"chain",v[6:].round(5).tolist(),flush=True)
            with open('tmp/red3b_br%d_%d.jsonl'%(br,seed),'a') as g: g.write(json.dumps(dict(br=br,v=v.tolist(),f=f))+'\n')
    print("done",ns,"solutions",k,"best",' '.join('%.0e'%x for x in np.sort(best)[:6]),"%.0fs"%(time.time()-t0))
