"""All rooted trees on the branch of NOTES.md, Sections 4-5: own search (numerical, evidence only).
Stages with equal nodes can be mixed: for T = I + tau (e_i e_j^T - e_i e_i^T), c_i = c_j, the tableau (T A T^-1, b T^-1) satisfies the same
caterpillar conditions.  The quadratic form B(y,z) = sum b_i y_i z_i on F_5 changes to B - tau b_i (y_i-y_j)(z_i-z_j), and y_19 is unchanged.
So the three mixing parameters (pairs (4,5): s; (15,16): s'; (11,12): not varied in nonlinear_branch.py) enter LINEARLY and are eliminated.
Nonlinear unknowns: c6, h2, h3, h6, c9 (c3 = c/2; c2 = c/4).  Equations: 4 values y_19 and 10 of B.
Run: python3 nonlinear_own.py test | python3 nonlinear_own.py (0|1) starts seed seconds [y19] [unnormalized]     (y19: only the four equations y_19 = 0)
Caution: BOTH residuals can tend to 0 without a solution (normalized: two nodes merge and |b| -> infinity, see classify.py)."""
import sys,time
import numpy as np
import certify_own as O
from certify_own import Q,I
from mpmath import mp,mpf
from scipy.optimize import least_squares
O.PREC=330; O.ONE=1<<330; mp.dps=50
ZK=[]
for k in(0,1): z=O.newton(O.START[k],7); ok,K=O.krawczyk(z,Q(1,10**45),False); assert ok; ZK.append(K)
PAIRS=((4,3),(11,10),(15,14))                                              # 0-based (i,j) with equal nodes
def f(q): return mpf(q.a+q.b)/(2*O.ONE)
def tableau(p,k,s=Q(1,3),sh=Q(2,5)):
    c6,h2,h3,h6,c9=[Q(float(q)) for q in p]; c=ZK[k][0]
    A,b,nod=O.build(ZK[k],c9,(c/4,None,s,c6),(h2,h3,sh,h6),False)
    A=np.array([[f(q) for q in r] for r in A],dtype=object); return A,np.array([f(q) for q in b],dtype=object),np.array([f(q) for q in nod],dtype=object)
def F5(A,c):
    """19x5 matrix, identity at stages 2..6, columns spanning F_5; asserts dim F_5 = 5"""
    sp=[]; new=[]
    for k in range(2,6):
        new=[A@v for v in new]+[c*v for v in new]+[A@c**(k-1)-c**k/k]; sp+=new
    M=[v/max(abs(q) for q in v) for v in sp if max(abs(q) for q in v)>mpf(10)**-25]; piv=[]; R=[v.copy() for v in M]; out=[]
    while len(out)<5:
        i,j=max(((i,j) for i in range(len(R)) for j in range(1,6) if j not in piv),key=lambda t:abs(R[t[0]][t[1]])); v=R[i]/R[i][j]; assert abs(R[i][j])>mpf(10)**-15
        R=[r-v*r[j] for r in R]; out=[o-v*o[j] for o in out]+[v]; piv.append(j)
    assert max(abs(q) for r in R for q in r)<mpf(10)**-12,"dim F_5"
    return np.array([out[piv.index(j)] for j in range(1,6)],dtype=object).T
IU=[(u,v) for u in range(4) for v in range(u,4)]
def equations(p,k,full=False,**kw):
    A,b,c=tableau(p,k,**kw); Y=F5(A,c); e2=np.abs(np.delete(Y[:,0],1).astype(float)).max(); assert e2<1e-12,"m is not a multiple of e_2"
    Y=Y[:,1:]; B=(Y.T*b)@Y; D=[b[i]*np.outer(Y[i]-Y[j],Y[i]-Y[j]) for i,j in PAIRS]
    y19=Y[18].astype(float); B0=np.array([B[u,v] for u,v in IU],float); M=np.array([[d[u,v] for u,v in IU] for d in D],float).T
    return (y19,B0,M,A,b,c,Y) if full else (y19,B0,M)
NORMALIZED=True
def invariant(p,k):
    """the same equations in a basis of F_5/<e_2> that is orthonormal for sum |b_i| y_i z_i (before mixing): independent of the choice of basis.
    (With the basis that is the identity at stages 3..6 the residual can tend to 0 without a solution: stage 6 decouples, b_6 -> 0; see refine_mp.py)"""
    _,_,_,A,b,c,Y=equations(p,k,True); w=np.array([abs(q) for q in b],dtype=object); V=[]
    for u in range(4):
        y=Y[:,u].copy()
        for _ in(0,1):
            for q in V: y=y-q*sum(w*q*y)
        V.append(y/mp.sqrt(sum(w*y*y)))
    Y=np.array(V,dtype=object).T; B=(Y.T*b)@Y; f2=[1. if u==v else 2**.5 for u,v in IU]
    D=[b[i]*np.outer(Y[i]-Y[j],Y[i]-Y[j]) for i,j in PAIRS]; tv=lambda X:np.array([float(X[q])*g for q,g in zip(IU,f2)])
    return (Y[18]*mp.sqrt(w[18])).astype(float),tv(B),np.array([tv(d) for d in D]).T
def resid(p,k,only=False):
    try: y,B,M=(invariant if NORMALIZED else equations)(p,k)
    except (AssertionError,ZeroDivisionError): return np.full(4 if only else 14,1e3)
    if only: return y
    n=np.linalg.norm(M,axis=0); n[n==0]=1; t=np.linalg.lstsq(M/n,B,rcond=1e-13)[0]; return np.concatenate([y,B-(M/n)@t])
def test():
    c=float(ZK[0][0]); p=[.4,1/15,1/9,.25,.8]; t0=time.time(); y,B,M,A,b,cc,Y=equations(p,0,True); print("one evaluation %.2fs"%(time.time()-t0))
    print("y19",y,"\nB",B,"\ncoefficients of the mixing of stages (4,5), (11,12), (15,16):\n",M.T)
    # the formula for the mixing, tested on the pair (11,12)
    tau=mpf(3)/10; T=np.array([[mpf(int(i==j)) for j in range(19)] for i in range(19)],dtype=object); Ti=T.copy(); T[11,11]=1-tau; T[11,10]=tau; Ti[11,11]=1/(1-tau); Ti[11,10]=-tau/(1-tau)
    A2=T@A@Ti; b2=b@Ti; Y2=F5(A2,cc)[:,1:]; B2=(Y2.T*b2)@Y2
    print("mixing formula, largest error:",float(max(abs(B2[u,v]-(mpf(B[n])-tau*mpf(M[n,1]))) for n,(u,v) in enumerate(IU))))
    print("rank of the 3 columns:",np.linalg.matrix_rank(M/np.linalg.norm(M,axis=0))," share of |B| that the (11,12) column can remove:",abs(M[:,1]@B)/np.linalg.norm(M[:,1])/np.linalg.norm(B))
    y2=equations(p,0,sh=Q(-1,3))[0]; print("y19 does not depend on s': change",np.abs(y2-y).max())
    A3,b3,c3=tableau(p,0,s=Q(5,7)); Y3=F5(A3,c3)[:,1:]
    # s changes only the normalization of the basis: stage 5 is mixed with stage 4
    s0,s1=mpf(1)/3,mpf(5)/7; m=(1-s0)/(1-s1); N=np.array([[mpf(int(i==j)) for j in range(4)] for i in range(4)],dtype=object); N[2,2]=m; N[2,1]=1-m
    print("s changes y19 only by a change of basis: error",float(max(abs(q) for q in Y3[18]@N-Y[18])))
if __name__=="__main__":
    if sys.argv[1]=="test": test(); sys.exit()
    k,N,seed,T=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]),float(sys.argv[4]); only='y19' in sys.argv[5:]; NORMALIZED='unnormalized' not in sys.argv[5:]; rng=np.random.default_rng(seed); c,g=float(ZK[k][0]),float(ZK[k][1]); t0=time.time(); R=[]; bad=0
    for it in range(N):
        sc=rng.choice([.5,1,3]); p=[c*(1+sc*rng.standard_normal()),g*rng.normal(.5,sc),g*rng.normal(.5,sc),g*(1+sc*rng.standard_normal()),rng.normal(.5,sc)]
        if resid(p,k,only)[0]==1e3: bad+=1; continue
        if not only:                                                       # phase 1: solve y_19 = 0 first
            q=least_squares(resid,p,args=(k,True),diff_step=1e-7,x_scale='jac',max_nfev=60); p=q.x; print('   phase 1 |y19| %.1e'%np.linalg.norm(q.fun),end=' ')
        r=least_squares(resid,p,args=(k,only),diff_step=1e-7,x_scale='jac',max_nfev=80,xtol=1e-12,ftol=1e-12,gtol=1e-12); R.append(np.linalg.norm(r.fun))
        print("%.3e status %d nfev %d"%(R[-1],r.status,r.nfev),["%.6g"%q for q in r.x],"|y19| %.1e %.0fs"%(np.linalg.norm(r.fun[:4]),time.time()-t0),flush=True)
        if time.time()-t0>T: break
    print("finished: zero",k,"starts",len(R),"without tableau",bad,"sorted residuals",["%.2e"%q for q in sorted(R)[:12]])
