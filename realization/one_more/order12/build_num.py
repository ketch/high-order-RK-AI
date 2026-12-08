"""From a solution of the reduced system to a 19-stage tableau (double precision or mpmath later).
Blocks: eta | F (stages 2..6) | T = tP_4 | G (2) | H (stages 14..18) | e.  See NOTES.md."""
import sys, numpy as np, itertools
from reduced_num import *

def opening(c,c2,c3,s,c6):
    """stages 1..6, type A.  Returns A6 (6x6), rows u4, r6 on stages 2..6 (index 0..4) and the functional data."""
    u,v=c2/c,c3/c
    # classical 4-stage family on [0,1], nodes 0,u,v,1
    b2=(2*v-1)/(12*u*(v-u)*(1-u)); b3=(1-2*u)/(12*v*(v-u)*(1-v)); b4=(6*u*v-4*u-4*v+3)/(12*(1-u)*(1-v))
    b1=1-b2-b3-b4
    a32=v*(v-u)/(2*u*(1-2*u))
    a43=b3*(1-v)/b4; a42=(b2*(1-u)-b3*a32)/b4
    A=np.zeros((6,6)); A[1,0]=u; A[2,1]=a32; A[2,0]=v-a32; A[3,1]=a42; A[3,2]=a43; A[3,0]=1-a42-a43
    bb=np.array([b1,b2,b3,b4,0,0]); A[4]=(bb-s*A[3])/(1-s); A=A*c
    nod=np.array([0,c2,c3,c,c]);
    u3=c*bb[1:5]; u4=np.array([0,0,s,1-s])
    r=c6/c; ap=6-5*r; bp=7*r-6; mu=(1-r)/r
    rr=(ap*u4+(bp-ap)/c*u3)/(nod[1:]-c6)
    z=(mu-rr@nod[1:])/c6
    A[5,1:5]=(u4-u3/c-rr@A[1:5,1:5])/z; A[5,0]=c6-A[5].sum()
    U4=np.append(u4,0); R6=np.append(rr,z)
    return A,U4,R6,mu

def Zmom(c,mu):
    k=np.arange(1,5); m4=c**k; m6=(k-1)*c**(k-1.); m6[0]=mu
    return np.array([m4,m6])          # moments of u4, rho6 in degrees 1..4
def solve(B,r,tol=1e-7):
    """coefficients x with x B = r; asserts solvability"""
    x,_,rk,_=np.linalg.lstsq(B.T,r,rcond=1e-13)
    assert np.abs(x@B-r).max()<tol*max(1,np.abs(r).max()), ("not in span",np.abs(x@B-r).max())
    return x

def build(sol, fixed, root, free, full=False):
    """free: c2,c3,s,c6 ; mirrored c2,c3,s,c6 ; """
    c,x11,cp=sol; ka,x9=fixed
    c10,M,L3=chain(c,ka,x9,x11,root)
    z7,z8,f9=left(c,ka,x9); la=-x9/(c-x9)*ka
    c8=c/(1+la); c6=free[3]; c7=c/(1-ka/(c/c6-1))      # ka=-(c/c7-1)(c/c6-1)
    mu=(c-c6)/c6
    Z=Zmom(c,mu)
    # right end: R = <P12,P13> as functionals on (1-t)P_4
    R,_=null(M,2); Rf=(gram@R).T
    Bas=np.array([Dw(1,cp),Dw(1,1.),Dw(2,cp),Dw(2,1.)]); co=np.array([solve(Bas,q,1e-6) for q in Rf])
    # P13 ~ D1'+ka' d1 : combination with coefficient of Dw(2,cp) zero; mirrored functional uses -d/dt
    v13=np.array([co[1,2],-co[0,2]]); q=v13@co; assert abs(q[3])<1e-6*np.abs(q).max(),q
    P13=R@v13/q[0]; kap=q[1]/q[0]
    v12=np.array([1.,0.]) if abs(co[0,2])>abs(co[1,2]) else np.array([0.,1.])
    q=v12@co; P12=R@v12/q[2]; lap=q[3]/q[2]
    cc=1-cp; h12=cc/(1+lap); c12=1-h12; h14=free[7]; h13=cc/(1-kap/(cc/h14-1)); c13=1-h13
    # rows of Q* = (functional on T | G-part)
    def row(f,g): return np.concatenate([f,g])
    f12=None
    # functionals killing P13: span of M and f12
    K,_=null(np.array([P13]),4); Qm=np.linalg.qr(M.T)[0]; K2=K-Qm@(Qm.T@K); f12=np.linalg.svd(K2)[0][:,0]
    f13=P13/np.linalg.norm(P13)
    rho=np.array([row(z7,[1,0]),row(z8,[0,1]),row(M[0],[0,0]),row(M[1],[0,0]),row(M[2],[0,0]),row(f12,[0,0]),row(f13,[0,0])])
    nodes=[c7,c8,x9,c10,x11,c12,c13]
    NA=np.zeros((7,7)); NC=np.diag(nodes)           # rho A = NA rho, rho C = NC rho
    # rho8: functional on degrees 1..4 of z8 J and z8 (t-c8)
    Zs=np.vstack([Z,z7[:4]])
    J4=np.zeros((5,4)); C4=np.zeros((5,4))
    for k in range(1,5): J4[k,k-1]=1/(k+1); C4[k,k-1]=1
    I4=np.eye(5)[:,:4]
    solve(Z,z7@J4); solve(Z,z7@(C4-c7*I4))
    NA[1,0]=solve(Zs,z8@J4)[2]; NC[1,0]=solve(Zs,z8@(C4-c8*I4))[2]
    for i in range(2,7):
        prev=rho[:i,:5][:min(i,5)]; f=rho[i,:5]
        NA[i,:len(prev)]=solve(prev,f@J0); NC[i,:len(prev)]=solve(prev,f@(C0-nodes[i]*I5))
    null12=np.zeros(7); null12[:5]=-solve(rho[:5,:5],f12); null12[5]=1   # null row ending at stage 12
    # two free numbers: rho13 A += a*null12, rho13 C += b*null12 ; fixed by the right condition (linear)
    mup=(cc-h14)/h14; Zh=Zmom(cc,mup)               # functionals of 1-t on degrees 1..4
    # weights (1-t)^j, j=1..4, as functionals on T
    from math import comb
    wj=np.array([[sum((-1)**i*comb(j,i)/(i+k+1) for i in range(j+1)) for k in range(1,6)] for j in range(1,5)])
    def mats(a,b):
        NA2=NA.copy(); NC2=NC.copy(); NA2[6]+=a*null12; NC2[6]+=b*null12
        Ri=np.linalg.inv(rho); return Ri@NA2@rho, Ri@NC2@rho
    nz=np.linalg.svd(Zh)[2][2:]                      # 2x4 normals of Zh
    def rc(a,b):
        Am,Cm=mats(a,b)
        return (nz@(wj@Am[:5,5:])).ravel(), (nz@(wj@Cm[:5,5:])).ravel()
    r0=rc(0,0); r1=rc(1,1)
    a=-(r0[0]@(r1[0]-r0[0]))/((r1[0]-r0[0])@(r1[0]-r0[0])); b=-(r0[1]@(r1[1]-r0[1]))/((r1[1]-r0[1])@(r1[1]-r0[1]))
    rr=rc(a,b); print("right condition residuals",np.abs(rr[0]).max(),np.abs(rr[1]).max())
    Am,Cm=mats(a,b)
    A6,u4,r6,_=opening(c,free[0],free[1],free[2],c6); c_F=A6.sum(1)
    B6,h4,q6,_=opening(cc,free[4],free[5],free[6],h14); c_H=B6.sum(1)
    n=19; A=np.zeros((n,n)); C=np.zeros((n,n)); F=slice(1,6);T=slice(6,11);G=slice(11,13);H=slice(13,18);e=18
    A[F,0]=C[F,0]=c_F[1:]; A[6,0]=C[6,0]=1
    A[F,F]=A6[1:,1:]; C[F,F]=np.diag(c_F[1:])
    A[6:13,6:13]=Am; C[6:13,6:13]=Cm
    W=np.array([u4,r6])
    for X,Xm in ((A,Am),(C,Cm)):
        for g in range(2): X[11+g,F]=-(solve(Z,Xm[5+g,:4],1e-6)@W)
    # t^6 = red + tL/lead ; e has polynomial tL6' (be=1)
    C[e,10]=1/tL[6]; A[e,10]=1/tL[6]/6
    # mirrored block H: stage 14..18 = mirrored stages 6..2
    rev=[4,3,2,1,0]
    A[H,H]=B6[1:,1:].T[np.ix_(rev,rev)]; C[H,H]=np.diag(1-c_H[1:][rev])
    Wh=np.array([h4,q6])
    for X,Xm in ((A,Am),(C,Cm)):
        sg=1 if X is A else -1                         # mirrored C is I-C
        for g in range(2):
            mom=wj@Xm[:5,5+g]*sg                       # functional on (1-t)^j of mirrored matrix
            X[H,11+g]=sg*(-(solve(Zh,mom,1e-6)@Wh))[rev]
    b=np.zeros(n); b[0]=1; b[T]=1/np.arange(2,7.); b[H]=1; b[e]=1
    C[e,G]=-(b[:18]@C[:18,G]); A[e,G]=-(b[:18]@A[:18,G])
    C[e,e]=1
    A[e,H]=c_H[1:][rev]-A[H,H].sum(0)
    eta=np.zeros(n); eta[0]=1
    nod=np.concatenate([[0],c_F[1:],nodes,1-c_H[1:][rev],[1]])
    return (A,C,eta,b,nod,rho) if full else (A,C,eta,b,nod)

def words_check(A,C,eta,b,L=11):
    """all caterpillar conditions: b w eta = <w(J,t)1>, |w|<=L, by meet in the middle over all words"""
    worst=np.zeros(L+1)
    cols=[(eta,np.array([1.]))]; level=[cols]
    X=eta[:,None]; Pm=np.array([[1.]])              # columns, polynomials (coeff rows)
    for k in range(L+1):
        val=b@X; ex=(Pm/np.arange(1,Pm.shape[1]+1)).sum(1)
        worst[k]=np.abs(val-ex).max()
        if k==L: break
        tP=np.hstack([np.zeros((len(Pm),1)),Pm]); JP=np.hstack([np.zeros((len(Pm),1)),Pm/np.arange(1,Pm.shape[1]+1)])
        X=np.hstack([A@X,C@X]); Pm=np.vstack([JP,tP])
    return worst
