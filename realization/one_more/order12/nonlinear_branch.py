"""Can the 9 free parameters of the branch in NOTES.md, Sections 4,5 give order 12 for nonlinear problems?  Numerical (evidence only).
Necessary (Section 7): for y, z in F_5 (products of total degree <= 10):  sum b_i y_i z_i = 0, and y_19 = 0.
c3 = c/2 is imposed, so that m = Ac - c^2/2 is a multiple of e_2; then F_5 = K e_2 + F', dim F' = 4, with the basis f_3..f_6 that is the
identity at stages 3..6.  Residual: 4 values y_19 and 10 values of the quadratic form; 7 unknowns s, c6; reflected c2, c3, s, c6; c9.
Run: python3 nonlinear_branch.py (0 or 1) starts seed [seconds] [max evaluations per start]"""
import sys, time, numpy as np
from build_exact import *
from mpmath import mp, mpf
from scipy.optimize import least_squares
DPS=40; K=mpfield(DPS); Zr=[zero(0,DPS),zero(1,DPS)]; last=[None]
def tableau(p,k):
    c,g,x=Zr[k]; s,c6,h2,h3,sh,h6,x9=[mpf(float(q)) for q in p]
    return build(K,c,g,x,x9,(c/4,c/2,s,c6),(h2,h3,sh,h6))
def F5tail(A,nod):
    """13x5 matrix of the values at stages 7..19 of the basis of F_5 that is the identity at stages 2..6"""
    c=np.array(nod,dtype=object); m=A@c-c*c/2; n=A[:,1]; V=[A[:,0]*0 for _ in range(1)]; V[0][1]=K.one
    V+= [n,c*n,c*c*n]; gen=[A@(c*n),A@n,A@(A@n),A@c**2-c**3/3,A@c**3-c**4/4,A@c**4-c**5/5]
    # choose five columns independent on stages 2..6, largest volume first (float decision only)
    best=None; import itertools
    cand=V+gen; M=np.array([[float(q) for q in v[1:6]] for v in cand]); M=M/np.linalg.norm(M,axis=1)[:,None].clip(1e-30)
    for I in itertools.combinations(range(len(cand)),5):
        d=abs(np.linalg.det(M[list(I)]))
        if best is None or d>best[0]: best=(d,I)
    B=np.array([cand[i] for i in best[1]],dtype=object); X=K.inv(B[:,1:6])@B
    for v in cand:                                        # all of them must lie in the span: dim F_5 = 5
        r=v-v[1:6]@X; assert max(abs(q) for q in r)<mpf(10)**(-12),"F_5"
    return X.T
def resid(p,k):
    try: A,b,nod=tableau(p,k); X=F5tail(A,nod)
    except (AssertionError,ZeroDivisionError) as ex: last[0]=ex; return np.full(14,1e3)
    Y=X[:,1:]; be=np.array([[sum(b[i]*Y[i,u]*Y[i,v] for i in range(19)) for v in range(4)] for u in range(4)])
    return np.array([float(Y[18,u]) for u in range(4)]+[float(be[u,v]) for u in range(4) for v in range(u,4)])
if __name__=="__main__":
    k=int(sys.argv[1]); rng=np.random.default_rng(int(sys.argv[3])); c,g,x=[float(q) for q in Zr[k]]; t0=time.time(); bad=0; res=[]
    for it in range(int(sys.argv[2])):
        p=[rng.uniform(-1,2),c*rng.uniform(.2,1.6),g*rng.uniform(.2,.9),g*rng.uniform(.2,.9),rng.uniform(-1,2),g*rng.uniform(.2,1.6),rng.uniform(0,1)]
        r0=resid(p,k)
        if r0[0]==1e3: bad+=1; print("no tableau:",last[0],flush=True) if bad<4 else None; continue
        s=least_squares(resid,p,args=(k,),diff_step=1e-7,x_scale='jac',max_nfev=int(sys.argv[5]) if len(sys.argv)>5 else 25); n=np.linalg.norm(s.fun); res.append(n)
        print("start %.2e end %.3e  y19 %.1e"%(np.linalg.norm(r0),n,np.abs(s.fun[:4]).max()),np.round(s.x,4),"%.0fs"%(time.time()-t0),flush=True)
        if time.time()-t0>(float(sys.argv[4]) if len(sys.argv)>4 else 45): break
    print("finished: starts",it+1,"without tableau",bad,"smallest residual",min(res,default=None))
