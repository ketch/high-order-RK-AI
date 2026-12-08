"""Gauss-Newton / Levenberg-Marquardt in multiprecision for the 14 equations of nonlinear_own.py (3 linear unknowns eliminated), from a given point.
Every equation is also shown relative to the size of its terms.   Run: python3 refine_mp.py (0|1) c6 h2 h3 h6 c9 [steps]"""
import sys,time
import numpy as np
from mpmath import mp,mpf,matrix
import certify_own as O
import nonlinear_own as N
from certify_own import Q
mp.dps=50; k=int(sys.argv[1]); p=[mpf(q) for q in sys.argv[2:7]]; steps=int(sys.argv[7]) if len(sys.argv)>7 else 25
toQ=lambda q:Q(int(mp.nint(q*mpf(2)**300)),1<<300)
def ev(p):
    c=N.ZK[k][0]; c6,h2,h3,h6,c9=[toQ(q) for q in p]
    A,b,nod=O.build(N.ZK[k],c9,(c/4,None,Q(1,3),c6),(h2,h3,Q(2,5),h6),False)
    f=N.f; A=np.array([[f(q) for q in r] for r in A],dtype=object); b=np.array([f(q) for q in b],dtype=object); c=np.array([f(q) for q in nod],dtype=object)
    Y=N.F5(A,c)[:,1:]; B=(Y.T*b)@Y; D=[b[i]*np.outer(Y[i]-Y[j],Y[i]-Y[j]) for i,j in N.PAIRS]
    return A,b,c,Y,[B[u] for u in N.IU],[[d[u] for u in N.IU] for d in D]
def dt(a,b): return mp.fsum(x*y for x,y in zip(a,b))
def res(p):
    A,b,c,Y,B,M=ev(p); r=list(B); Qs=[]
    for m in M:                                                             # orthogonalize, project
        m=list(m)
        for _ in(0,1):
            for q in Qs: t=dt(q,m); m=[x-t*y for x,y in zip(m,q)]
        n=mp.sqrt(dt(m,m)); m=[x/n for x in m]; Qs.append(m)
    for _ in(0,1):
        for q in Qs: t=dt(q,r); r=[x-t*y for x,y in zip(r,q)]
    return [Y[18][u] for u in range(4)]+r,(A,b,c,Y,B,M)
nr=lambda r:mp.sqrt(dt(r,r)); la=mpf(10)**-6; r,D=res(p); t0=time.time()
for it in range(steps):
    J=matrix(14,5)
    for j in range(5):
        h=mpf(10)**-18*(1+abs(p[j])); q=list(p); q[j]+=h; rj,_=res(q)
        for i in range(14): J[i,j]=(rj[i]-r[i])/h
    G=J.T*J; gr=J.T*matrix(r)
    while True:
        H=G.copy()
        for j in range(5): H[j,j]*=1+la
        d=mp.lu_solve(H,-gr); q=[a+b for a,b in zip(p,d)]
        try: rq,Dq=res(q); good=nr(rq)<nr(r)
        except (AssertionError,ZeroDivisionError): good=False
        if good or la>mpf(10)**12: break
        la*=8
    if not good: print("no further decrease"); break
    p,r,D=q,rq,Dq; la/=10
    if it%max(1,steps//12)==0 or it==steps-1: print("%3d |r| %s  la %s  p %s  %.0fs"%(it,mp.nstr(nr(r),5),mp.nstr(la,2),[mp.nstr(t,12) for t in p],time.time()-t0),flush=True)
A,b,c,Y,B,M=D
print("y19 / max|y|:",[mp.nstr(Y[18][u]/max(abs(t) for t in Y[:,u]),3) for u in range(4)])
print("equations for B after elimination, relative to the largest term:",[mp.nstr(r[4+n]/max(abs(b[i]*Y[i][u]*Y[i][v]) for i in range(19)),3) for n,(u,v) in enumerate(N.IU)])
print("nodes",[mp.nstr(t,6) for t in c]); print("b",[mp.nstr(t,5) for t in b]); print("singular values of J:",[mp.nstr(t,4) for t in mp.svd_r(J,compute_uv=False)])
a=[dt([mpf(x) for x in m],[mpf(x) for x in m]) for m in M]; Gm=matrix(3,3); R=matrix(3,1)
for i in range(3):
    R[i]=dt(M[i],B)
    for j in range(3): Gm[i,j]=dt(M[i],M[j])
print("sigma for the pairs (4,5),(11,12),(15,16):",[mp.nstr(t,10) for t in mp.lu_solve(Gm,R)])
