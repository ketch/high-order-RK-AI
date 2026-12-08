"""Reduced system for (p,n)=(12,19), type A openings, generic branch (numerical).
T = tP_4 = tP_5/(t L6'), T* = row functionals; J0,C0 = compressions of J and t.
Parameters c, kappa, x9=c9, x11=c11, choice of root for c10; unknown c' for the right end.
Run: python3 reduced_num.py [number of starts] [seed]"""
import sys, numpy as np
from math import factorial
from numpy.polynomial import polynomial as P
from scipy.optimize import least_squares
# t L_6'(t), shifted Legendre, coefficients in degrees 1..6
L6 = np.array([1.,-42,420,-1680,3150,-2772,924])
dL = P.polyder(L6); tL = np.concatenate([[0.],dL]); assert len(tL)==7
assert abs(P.polyval(1.,L6)-1)<1e-9
# basis t^1..t^5 of T; reduce t^6 modulo tL
red = -tL[1:6]/tL[6]
C0 = np.zeros((5,5)); J0 = np.zeros((5,5))
for k in range(1,6):
    img = np.zeros(5)
    if k<5: img[k]=1
    else: img=red.copy()
    C0[:,k-1]=img; J0[:,k-1]=img/(k+1)
def D(m,x,deg=5):
    """functional f -> f^(m)(x) on t^1..t^deg"""
    return np.array([ (factorial(k)/factorial(k-m)*x**(k-m) if k>=m else 0.) for k in range(1,deg+1)])
def onT(m,x): return D(m,x,5)
tLv = tL[1:7]
def left(c,ka,x):
    v = -(D(2,c,6)@tLv + ka*D(2,0,6)@tLv)/(D(1,0,6)@tLv)
    s = -x/(c-x)
    z7 = onT(1,c)+ka*onT(1,0)
    z8 = onT(2,c)+s*(ka*onT(2,0)+v*onT(1,0))
    f9 = onT(2,c)+ka*onT(2,0)+v*onT(1,0)
    return z7,z8,f9
def null(M,d):
    u,s,vt = np.linalg.svd(M); return vt[-d:].T, s
I5=np.eye(5)
def stage10(L3):
    """L3 rows z7,z8,f9 (3x5). Find y with a functional f10 outside span(f9): f J0 N = f (C0-y) N = 0."""
    N,_=null(L3,2)                       # 5x2
    # work in a complement of f9
    Qm=np.linalg.svd(L3[2:3])[2][1:]     # 4x5, rows orthogonal to f9
    M0=np.hstack([Qm@J0@N, Qm@C0@N]); M1=np.hstack([np.zeros((4,2)), -Qm@N])
    # det(M0+y M1) is a quadratic in y
    ys=np.array([-1.,0.,1.]); d=[np.linalg.det(M0+y*M1) for y in ys]
    a=(d[2]+d[0])/2-d[1]; b=(d[2]-d[0])/2; cc=d[1]
    return np.roots([a,b,cc]), Qm, M0, M1
def f10_of(y,Qm,M0,M1):
    n,s=null((M0+y*M1).T,1); return n[:,0]@Qm
def stage11(L4,y):
    N,_=null(L4,1)
    G=np.hstack([J0@N,(C0-y*I5)@N])
    K,_=null(G.T,3)                      # 5x3: columns = functionals satisfying the conditions
    # remove span(f9,f10)
    Q,_=np.linalg.qr(L4[2:4].T)
    K2=K-Q@(Q.T@K); u,s,vt=np.linalg.svd(K2); return u[:,0], s
# right end: polynomials R=<P12,P13> in T killed by f9,f10,f11. As functionals on weights (1-t)s, s in P_4.
gram=np.array([[1/(i+k+1)-1/(i+k+2) for k in range(1,6)] for i in range(5)]) # <(1-t)t^i , t^k>
def Dw(m,x):
    """omega -> omega^(m)(x) on omega=(1-t)t^i"""
    out=[]
    for i in range(5):
        w=np.zeros(7); w[i]=1; w[i+1]=-1
        out.append(P.polyval(x,P.polyder(w,m)) if m>0 else P.polyval(x,w))
    return np.array(out)
def right_space(M):
    R,_=null(M,2)                        # 5x2 coefficient vectors
    return (gram@R).T                    # 2x5 functionals
def chain(c,ka,x9,x11,root):
    z7,z8,f9=left(c,ka,x9); L3=np.array([z7,z8,f9])
    L3=L3/np.linalg.norm(L3,axis=1)[:,None]
    r,Qm,M0,M1=stage10(L3)
    if np.iscomplexobj(r): return None
    y=np.sort(r)[root]; f10=f10_of(y,Qm,M0,M1)
    L4=np.vstack([L3,f10]); f11,s=stage11(L4,x11)
    return y,np.array([L3[2],f10,f11]),L3
def residual(u,fixed,root):
    c,ka,x11=u[0],fixed[0],u[1]; x9=fixed[1]; cp=u[2]
    ch=chain(c,ka,x9,x11,root)
    if ch is None: return np.full(3,1e2)
    y,M,_=ch; R=right_space(M); R=np.linalg.qr(R.T)[0].T
    d1=Dw(1,cp); dd=Dw(1,1.); d2=Dw(2,cp); d22=Dw(2,1.)
    S=np.array([d1/np.linalg.norm(d1),dd/np.linalg.norm(dd)])
    m=np.vstack([R,S]); sv=np.linalg.svd(m)[1]      # need rank 3: smallest singular value 0 (2 equations)
    # R contained in span(d1,dd,d2,d22): normal vector nu
    B=np.array([d1,dd,d2,d22]); B=B/np.linalg.norm(B,axis=1)[:,None]
    nu,_=null(B,1); r3=R@nu[:,0]                     # 2 equations, one follows from rank condition
    # rank condition: project S complement
    QS=np.linalg.svd(S)[2][2:]                       # 3x5
    W=R@QS.T                                         # 2x3 must have rank 1 -> 2x2 minors
    mi=np.array([W[0,0]*W[1,1]-W[0,1]*W[1,0],W[0,0]*W[1,2]-W[0,2]*W[1,0],W[0,1]*W[1,2]-W[0,2]*W[1,1]])
    return np.concatenate([mi,r3])
if __name__=="__main__":
    n=int(sys.argv[1]) if len(sys.argv)>1 else 200
    rng=np.random.default_rng(int(sys.argv[2]) if len(sys.argv)>2 else 0)
    found=0
    for it in range(n):
        fixed=[rng.normal()*2, rng.uniform(-.2,1.2)]; root=int(rng.integers(2))
        u0=[rng.uniform(0,1),rng.uniform(-.2,1.2),rng.uniform(0,1)]
        try: s=least_squares(residual,u0,args=(fixed,root),xtol=1e-15,ftol=1e-15,gtol=1e-15,max_nfev=200)
        except (ValueError,np.linalg.LinAlgError) as e: print("failed start",it,e); continue
        if np.abs(s.fun).max()<1e-11:
            c,x11,cp=s.x; ch=chain(c,fixed[0],fixed[1],x11,root)
            found+=1; print("c=%.6f ka=%.5f c9=%.6f c10=%.6f c11=%.6f c'=%.6f res %.1e"%(c,fixed[0],fixed[1],ch[0],x11,cp,np.abs(s.fun).max()))
    print("found",found,"of",n)
