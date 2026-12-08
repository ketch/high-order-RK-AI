"""e=5 (or 6), w=3: the two branches of the chain equations (NOTES.md). A: T=psi p1 J, H=psi p0. B: T=psi p0, H=psi p1 J.
python3 red5.py e K branch nstarts seed"""
import sys, time
from rev2 import *
def psis(a,d,mk,xs,n):
    y,w=GLQ; y=y/d; w=w/d; W=w*(1-d*y)
    for m in mk: W=W*(1-d*y-a*m)
    BY=basis(y)[:n]; out=[BY@W]; W=W.copy()
    for x in xs[::-1]: W=W*(y-x); out.insert(0,BY@W)
    r=np.zeros((len(out),N+1)); r[:,:n]=[nrm(o) for o in out]; return r
def resid(v,e,mk,I,branch,detail=False):
    a,d,s1,s2=v[:4]; xs=v[4:4+I]; psi=psis(a,d,mk,xs,e+2); PJ=psi@JM; PJ=PJ/np.linalg.norm(PJ,axis=1)[:,None]   # functional f -> psi(J f)
    q0=RV[e][0]; U=seedU(q0,e+1); q=U[e-2][0]; t1=lambda u,s:TM@u-s*u; Jq=nrm(JM@q); b=nrm(t1(q,s1)); r=[]
    if branch=='A': T,H=PJ[1],psi[0]
    else: T,H=psi[0],PJ[1]
    r+=[T@Jq,T@nrm(JM@Jq),T@nrm(JM@b),T@nrm(t1(b,s2))]
    if branch=='B': r.append(H@nrm(JM@Jq))
    L=U[e]
    for f in (T,H):
        g=f.copy(); g[e+1:]=0; L=cut(L,g)
    for k in range(1,I+1):
        if k>1 :
            for u in L: r.append(PJ[k]@u)
        L=cut(L,psi[k])
        if not L: break
    if detail: s3=(H@(TM@Jq))/(H@Jq); return dict(a=a,d=d,s=[s1,s2,s3],xs=xs.tolist(),Tb=T@b,HJq=H@Jq)
    return np.array(r)
if __name__=='__main__':
    e,K=int(sys.argv[1]),int(sys.argv[2]); br=sys.argv[3]; ns=int(sys.argv[4]); rng=np.random.default_rng(int(sys.argv[5])); sol=MARKS[K]; I=K+1-len(sol[0]); n=4+I
    lo=np.full(n,-6.0); hi=np.full(n,6.0); lo[:2]=.1; hi[:2]=1.2; best=[]; t0=time.time(); k=0
    for t in range(ns):
        mk=sol[rng.integers(len(sol))]; v=np.concatenate([rng.uniform(.2,1,2),rng.uniform(-.3,1.5,2),rng.uniform(0,1.5,I)])
        s=least_squares(resid,v,args=(e,mk,I,br),bounds=(lo,hi),max_nfev=200,xtol=1e-15,ftol=1e-15,gtol=1e-15); res=np.sqrt(2*s.cost); best.append(res)
        if res<1e-11:
            k+=1
            if k<9: print("%.0e"%res,"sv %.0e"%np.linalg.svd(s.jac,compute_uv=False)[-1],{a:np.round(b,4).tolist() for a,b in resid(s.x,e,mk,I,br,True).items()})
    print("e",e,"K",K,br,"equations",len(s.fun),"unknowns",n,"solutions",k,"best",' '.join('%.0e'%x for x in np.sort(best)[:8]),"%.0fs"%(time.time()-t0))
