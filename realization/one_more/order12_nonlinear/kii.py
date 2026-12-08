"""Branch K-II (left end, all trees) with middle stages 9,10,11 and a reflected end of type A-I, via functionals.
Scaled variable tau = t/a.  z = (p,q,c9,a,c10,c11,cp): p=c7/a, q=c8/a, nodes c9..c11 divided by a, cp = node c' of the reflected opening."""
import numpy as np
K=np.arange(1,7)                       # degrees 1..6
Lc=np.array([42.,-420,-420,0,0,0])     # replaced below
from numpy.polynomial import legendre, polynomial as Po
_l=legendre.leg2poly([0]*6+[1]); _s=np.array([0.]);                      # L_6 shifted, derivative
for k in range(len(_l)-1,-1,-1): _s=Po.polyadd(Po.polymul(_s,[-1,2]),[_l[k]])
LP=Po.polyder(_s); TL=np.concatenate([[0],LP])     # t L_6'(t), coefficients of t^0..t^6
def dl(x): return x**K*1.0
def t8(p,q):
    k=np.arange(1,5); t7=10*p**3-15*p**4+6*p**5
    rho=k-1.; rho[0]=1/p-1
    M=np.array([np.ones(4),rho,p**k-t7,1./(k+1)]).T      # coefficients: ., ., ., t8
    return np.linalg.solve(M,q**(k+1)/(k+1))[3]
def null(M,m):
    U,S,V=np.linalg.svd(M); return V[-m:],S
def vec(co,Z):                        # functional phi with phi J = sum co Z on degrees 1..5; phi[t] filled later
    r=co@Z; f=np.zeros(6); f[1:]=K[1:]*r[:5]; return f
def eqs(z,detail=False):
    p,q,c9,a,c10,c11,cp=z
    t7=10*p**3-15*p**4+6*p**5
    z7=dl(p)-t7; z8=dl(q)-t8(p,q); tl=TL[1:]*a**K
    # stage 9: k=2..5
    k=np.arange(2,6); Z=np.array([z7,z8])
    def mat(c,Z): return np.concatenate([np.array([(k+1)*r[k-1]-c*k*r[k-2] for r in Z]),-np.array([r[k-1] for r in Z])]).T
    def finish(co,c,Z):
        m=len(Z); f=vec(co[:m],Z); f[0]=(f[1]-co[m:]@Z[:,0])/c; return f
    M=mat(c9,Z); M=M/np.linalg.norm(M,axis=0); v,S=null(M,1); co=v[0]/np.linalg.norm(mat(c9,Z),axis=0)
    e=[np.linalg.det(M)]; f9=finish(co,c9,Z); f9/=np.linalg.norm(f9); e.append(f9@tl/np.linalg.norm(tl))
    def nxt(c,Z,old):
        M=mat(c,Z); s=np.linalg.norm(M,axis=0); v,S=null(M/s,2*len(Z)-4); X=np.array([finish(w/s,c,Z) for w in v])
        Q=np.linalg.qr(np.array(old).T)[0]; X=X-(X@Q)@Q.T; U,S,V=np.linalg.svd(X); return V[:len(X)-len(old)]
    f10=nxt(c10,np.array([z7,z8,f9]),[f9])[0]; e.append(f10@tl/np.linalg.norm(tl))
    X=nxt(c11,np.array([z7,z8,f9,f10]),[f9,f10]); y=X@tl; f11=np.array([y[1],-y[0]])@X; f11/=np.linalg.norm(f11)
    Phi=np.array([f9,f10,f11])/a**K         # functionals on t^k; weights om in (1-t)P_4 with <om t^k> = Phi
    G=np.array([[BE(i,kk) for i in range(1,6)] for kk in range(1,7)])     # <(1-t)^i t^k>
    UR=np.linalg.lstsq(G,Phi.T,rcond=None)[0].T                           # coefficients in s^1..s^5, s=1-t
    Q=np.linalg.qr(UR.T)[0]
    ps=np.array([0,0,cp**2/3,-cp/2,1/5]); ps/=np.linalg.norm(ps); r=ps-Q@(Q.T@ps)
    B=np.linalg.svd(Q.T)[2][3:]                                            # complement (2x5)
    e+=[np.linalg.norm(r)] if detail else []
    i=np.arange(1,6); d0=np.array([1,0,0,0,0.]); dc=i*cp**(i-1.)
    # 2-dim space orthogonal to UR = reflected Z2; must contain D_cp + kappa d_0 : 3 x 2 matrix of rank 1
    MM=np.array([UR@dc,UR@d0]); MM=MM/np.linalg.norm(MM,axis=1)[:,None]
    return e,UR,ps,B,(f9,f10,f11,Phi),MM
from math import factorial as ff
def BE(i,j): return ff(i)*ff(j)/ff(i+j+1)
def F(z):
    try:
        e,UR,ps,B,_,MM=eqs(z)
    except np.linalg.LinAlgError: return np.full(6,10.)
    # sign/rotation independent residuals: use squared-free smooth form via projector onto UR
    Q=np.linalg.qr(UR.T)[0]; r=ps-Q@(Q.T@ps)
    cr=np.cross(MM[0],MM[1])     # 3 components (rank 1 of the 3x2 matrix), depends on basis by rotation only
    return np.concatenate([e,r,cr])
