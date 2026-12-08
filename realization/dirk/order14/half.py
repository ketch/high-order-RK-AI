"""One half (origin stage + 9 stages) of a DIRK method of order 14 with 20 stages, linear problems. Double precision.
Spaces U(j) (subspace of t P_{j-1}) in the basis phi_i = t p_i(t), p_i orthonormal for the weight t(1-t) on [0,1].
In this basis <f(1-t) g(t)> = sum (-1)^i f_i g_i."""
import numpy as np
from numpy.polynomial import polynomial as Po
from fractions import Fraction as Fr
from math import factorial
N=9
def _basis():
    from mpmath import mp, mpf, sqrt, matrix
    mp.dps=60
    ip=lambda f,g: sum(a*b*(mpf(1)/(i+k+2)-mpf(1)/(i+k+3)) for i,a in enumerate(f) for k,b in enumerate(g))
    B=[]
    for n in range(N):
        v=[mpf(0)]*N; v[n]=mpf(1)
        for rep in range(2):
            for b in B:
                c=ip(v,b); v=[x-c*y for x,y in zip(v,b)]
        s=sqrt(ip(v,v)); B.append([x/s for x in v])
    co=lambda f: [ip(f,b) for b in B]          # coordinates of t f
    T=np.zeros((N,N)); Jm=np.zeros((N,N))
    for k in range(N-1):
        f=B[k]
        T[:,k]=[float(x) for x in co([mpf(0)]+f[:-1])]
        # J(t f) = t * sum f_i t^{i+1}/(i+2)
        Jm[:,k]=[float(x) for x in co([mpf(0)]+[f[i]/(i+2) for i in range(N-1)])]
    M=np.array([[float(x) for x in b] for b in B]).T   # M[i,k]: coefficient of t^{i+1} in phi_k
    return T,Jm,M
T,Jm,M=_basis()
fac=np.array([factorial(j) for j in range(1,N+1)],float)
def orth(A):
    return np.linalg.qr(A)[0]
def cut(U,nu):
    """orthonormal basis of U cap ker nu"""
    v=nu@U
    q=np.linalg.qr(np.concatenate([v[:,None],np.eye(len(v))],1))[0][:,1:len(v)]
    return U@q
def null1(A):
    """unit vector orthogonal to the columns of A"""
    u,s,_=np.linalg.svd(A); return u[:,-1],s
class Bad(Exception): pass
def pencil_roots(f,deg):
    xs=np.cos(np.pi*(np.arange(deg+1)+.5)/(deg+1))*1.5+.5
    c=np.polyfit(xs,[f(x) for x in xs],deg)
    return np.roots(c)
def half(th,xi,ka5,x6,ka7,x7,ka9,br=(0,0,0),info=None,stop=False):
    """br: indices of the real roots for x5 (2), x8 (2), x9 (3)"""
    def pick(r,i,drop=None):
        r=r[abs(r.imag)<1e-9*(1+abs(r))].real
        if drop is not None:
            r=np.delete(r,np.argmin(abs(r-drop)))
        r=np.sort(r)
        if len(r)<=i: raise Bad
        return r[i]
    nu=np.zeros(N); nu[0]=1.
    for j in range(1,5): nu[j]=xi*nu[j-1]/(j+1-th)
    s=(nu*fac)[:N]@M; s[5:]=0                         # s_3 on t P_4
    I=np.eye(N)
    U5=cut(I[:,:5],s); U4=cut(cut(I[:,:4],s),(s@Jm)[:]*(np.arange(N)<4))
    d=lambda x: np.linalg.det(U5.T@np.hstack([Jm@U4-ka5*U4,T@U4-x*U4]))
    x5=pick(pencil_roots(d,2),br[0])
    S=U5.T@np.hstack([Jm@U4-ka5*U4,T@U4-x5*U4]); v,_=null1(S); nu5=U5@v
    U4=cut(U4,nu5); U5=cut(U5,nu5)                    # dims 1, 3
    S=np.hstack([Jm@U5,T@U5-x6*U5]); nu6,s6=null1(S[:6]); nu6=np.append(nu6,np.zeros(N-6))
    U6=cut(I[:,:6],nu6); U5=cut(U5,nu6)               # 5, 2
    S=U6.T@np.hstack([Jm@U5-ka7*U5,T@U5-x7*U5]); v,_=null1(S); nu7=U6@v
    U6=cut(U6,nu7); U5=cut(U5,nu7)                    # 4, 1
    # stage 8: J U6 + (t-x)U6 in t P_6 (7 dims) has rank <= 7 automatically; rank 6 needed
    u=U5[:,0]; Ju=Jm@u; c=U6.T@Ju; U6r=cut(U6,U6@c)     # complement of Ju in U6
    d=lambda x: np.linalg.det(np.hstack([Jm@U6,T@U6r-x*U6r])[:7])
    x8=pick(pencil_roots(d,3),br[1],drop=0.)
    S=np.hstack([Jm@U6,T@U6-x8*U6])[:7]; v,s8=null1(S); nu8=np.append(v,[0,0])
    U7=cut(I[:,:7],nu8); U6=cut(U6,nu8)                 # 6, 3
    if stop: return U6                                  # calib13.py: 1+8 stages
    d=lambda x: np.linalg.det(U7.T@np.hstack([Jm@U6-ka9*U6,T@U6-x*U6]))
    x9=pick(pencil_roots(d,3),br[2])
    S=U7.T@np.hstack([Jm@U6-ka9*U6,T@U6-x9*U6]); v,_=null1(S); nu9=U7@v
    U7=cut(U7,nu9); U6=cut(U6,nu9)                      # 5, 2
    if info is not None: info.update(nodes=[xi,x5,x6,x7,x8,x9],ka=[0,ka5,0,ka7,0,ka9],nu=[s,nu5,nu6,nu7,nu8,nu9],s8=s8)
    return U6,U7
D=np.diag((-1.)**np.arange(N))
def residual(p,br):
    a=half(*p[:7],br=br[0]); b=half(*p[7:],br=br[1])
    R1=(b[0]@b[0].T)@D@(a[1]@a[1].T); R2=(a[0]@a[0].T)@D@(b[1]@b[1].T)
    return np.concatenate([R1[:6,:7].ravel(),R2[:6,:7].ravel()])
