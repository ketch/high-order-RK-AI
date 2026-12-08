"""Build a 19-stage tableau (double precision) on branch K-II x hat-A-I (alternative 1) from a solution (p,q,c9,a,c10) of the middle equations.
free: c11, reflected c2,c3 (ratios to c'), s, c6.   Then 4 equations remain for all trees: t_19, sum b t^2, sum b c t^2, sum b t h."""
import numpy as np, sys
from mid import left,right,words,Uspace,Po,polyJ,polyT
from chain import hat,chain,TL,BE
from search_I1 import track,ratios
TLf=lambda x: Po.polyval(x,TL)
def leftmid(sol,c11):
    p,q,c9,a,c10=sol; A8,c8,n8=left(a,p*a,q*a); A=np.zeros((11,11)); A[:8,:8]=A8
    c=np.concatenate([c8,[c9*a,c10*a,c11]]); n=np.concatenate([n8,[0,0,0]])
    W=[0,4,6,7]; g=np.zeros(11); f5=lambda i: A[i]@c**4-c[i]**5/5
    for i in (4,6,7): g[i]=f5(i)
    B=np.array([[g[i],c[i]*g[i],A[i]@(c*c*n)] for i in (4,6,7)])
    ab=np.linalg.solve(B,[A[i]@c**5-c[i]**6/6 for i in (4,6,7)]); gb=np.linalg.solve(B,[A[i]@g for i in (4,6,7)])
    lb=np.linalg.solve(B,[TLf(c[i]) for i in (4,6,7)])
    xi=(A[4]@(c*n))/g[4]; chk=[]
    for i in (8,9,10):
        J=[0]+list(range(2,i)); x=c[i]; M=[];r=[]
        for k in range(4): M.append(c**k); r.append(x**(k+1)/(k+1))
        M.append(n); r.append(0); M.append(c*n-xi*c**4); r.append(-xi*x**5/5)
        # t = M5 a - x^5/5 ; h = a c^2 n
        def rel(col,rhs0,co):  # a.col - rhs0 = co0 t + co1 x t + co2 h
            M.append(col-(co[0]+co[1]*x)*c**4-co[2]*c*c*n); r.append(rhs0-(co[0]+co[1]*x)*x**5/5)
        rel(c**5,x**6/6,ab); rel(g,0,gb); rel(0*c,-TLf(x),lb)
        M=np.array(M)[:,J]; r=np.array(r); sc=np.abs(M).max(1); M/=sc[:,None]; r/=sc
        z,_,rk,S=np.linalg.lstsq(M,r,rcond=1e-13); chk.append((np.abs(M@z-r).max(),S[-1])); A[i,J]=z; g[i]=f5(i)
    return A,c,g,n,chk
def rightpar(sol,c11,r2,r3,rs,r6,Pi):
    p,q,c9,a,c10=sol; f=hat(a,Pi); cp=ratios(a,Pi)[0]
    psi=f[1:]/np.arange(2,7)                  # phihat J on s^1..s^5 = C (D + kappa d0)
    C=psi[4]/(5*cp**4); ka=psi[0]/C-1
    c7=cp/(1-ka/(cp/r6-1)) if abs(cp/r6-1)>0 else np.nan     # ka = -(c/c6-1)(c/c7-1)
    c7=cp/(1-ka/(cp/r6-1)); x=1-c11
    la=-x/(cp-x)*ka; c8=cp/(1+la)
    target=np.array([psi,f[1:]-x*f[:5]])      # reflected Z2 on s^1..s^5
    V=np.linalg.svd(target/np.linalg.norm(target,axis=1)[:,None])[2][2:]          # must kill zeta8
    i=np.arange(1,6); z8=[]
    for w in (0.,1.):
        B,d=right((r2*cp,r3*cp,cp,rs,r6,c7,c8,w)); z8.append(V@(d[7]**i-sum(l*x**i for l,x in zip(right.lam,d[1:6]))))
    D=z8[1]-z8[0]; w=-(D@z8[0])/(D@D); B,d=right((r2*cp,r3*cp,cp,rs,r6,c7,c8,w))
    return B,d,np.linalg.norm(z8[0]+w*D),(cp,ka,c7,c8,w)
def join(A1,c1,B,d,Lmax=11):
    """A = [[A1,0],[K,A2]], b=(b1,1), eta=(1,eta2); linear least squares over all words (each word crosses the cut at most once)"""
    n1,n2=len(c1),len(d); P=np.eye(n2)[::-1]; A2=P@B.T@P; c2=(1-d)[::-1]; nu=n1+n2+n1*n2
    X=np.ones((1,n1)); L=np.zeros((1,n2,nu)); L[0,:,n1:n1+n2]=np.eye(n2); Pl=np.zeros((1,13)); Pl[0,0]=1
    rows=[];rhs=[]; w=1/np.arange(1,14.)
    sel=np.zeros((n2,n1,nu)); 
    for i in range(n2):
        for j in range(n1): sel[i,j,n1+n2+i*n1+j]=1
    for l in range(Lmax+1):
        E=L.sum(1); E[:,:n1]+=X; rows.append(E); rhs.append(Pl@w)
        if l==Lmax: break
        LA=np.einsum('ij,wjk->wik',A2,L)+np.einsum('wj,ijk->wik',X,sel); LC=c2[None,:,None]*L
        XA=X@A1.T; XC=X*c1; PA=np.zeros_like(Pl); PA[:,1:]=Pl[:,:-1]/np.arange(1,13); PC=np.zeros_like(Pl); PC[:,1:]=Pl[:,:-1]
        X=np.concatenate([XA,XC]); L=np.concatenate([LA,LC]); Pl=np.concatenate([PA,PC])
    # A eta = C eta on block 2 : K 1 + A2 eta2 = c2 eta2
    E=np.einsum('j,ijk->ik',np.ones(n1),sel); E[:,n1:n1+n2]+=A2-np.diag(c2); rows.append(E); rhs.append(np.zeros(n2))
    M=np.concatenate(rows); r=np.concatenate(rhs); sc=np.abs(M).max(1); M=M/sc[:,None]; r=r/sc; cs=np.linalg.norm(M,axis=0)
    z,_,rk,S=np.linalg.lstsq(M/cs,r,rcond=1e-14); res=np.abs((M/cs)@z-r).max(); z=z/cs
    b1,e2,Km=z[:n1],z[n1:n1+n2],z[n1+n2:].reshape(n2,n1)
    # scale block 2 so that eta = 1
    A=np.zeros((n1+n2,)*2); A[:n1,:n1]=A1; A[n1:,:n1]=Km/e2[:,None]; A[n1:,n1:]=A2*e2[None,:]/e2[:,None]
    return A,np.concatenate([b1,e2]),np.concatenate([c1,c2]),(res,rk,S[-1]/S[0],e2)
def catres(A,b,Lmax=11):
    c=A.sum(1); X=np.ones((1,len(b))); Pl=np.zeros((1,13)); Pl[0,0]=1; m=[]; w=1/np.arange(1,14.)
    for l in range(Lmax+1):
        m.append(np.abs(X@b-Pl@w).max())
        PA=np.zeros_like(Pl); PA[:,1:]=Pl[:,:-1]/np.arange(1,13); PC=np.zeros_like(Pl); PC[:,1:]=Pl[:,:-1]
        X=np.concatenate([X@A.T,X*c]); Pl=np.concatenate([PA,PC])
    return np.array(m)
def build(sol,c11,r2=.3,r3=.6,rs=.3,r6=.4):
    p,q,c9,a,c10=sol; o=track(p,q,(c9,a,c10)); A1,c1,g,n,chk=leftmid((p,q,o[0],o[1],o[2]),c11)
    B,d,mis,inf=rightpar((p,q,o[0],o[1],o[2]),c11,r2,r3,rs,r6,o[3]); A,b,c,js=join(A1,c1,B,d); return A,b,c,(chk,mis,inf,js)
def nonlinear(A,b):
    """t = F_5 element on the stages >= 5 (0 at 2,3,4,6); h = A(c^2 n)"""
    c=A.sum(1); n=np.zeros(19); n[[2,3,5]]=1,-4,A[5,1]/A[2,1]
    t=A@c**4-c**5/5; t[[1,2,3,5]]=0; h=A@(c*c*n); h[[1,2,3,5]]=0; return t,h,np.array([t[18],b@t**2,b@(c*t*t),b@(t*h)])
if __name__=='__main__':
    np.set_printoptions(linewidth=200,precision=5,suppress=False)
    S=[[0.2434535018,0.6587539722,3.2183210029,0.4769466457,4.6782237826],[1.0313751414,-0.5169349316,1.0163298899,0.2743941607,2.9335215192],
       [2.3609674179,0.1429354135,1.1634563069,0.3421910947,6.6422735752]]
    for s in S:
        A,b,c,i=build(s,.45); print('chk',i[0]); print('mis %.1e'%i[1],i[2]); print('join res %.1e rank %d smin %.1e'%i[3][:3]); print('c',c); print('b',b); print('cat',catres(A,b))
        t,h,e=nonlinear(A,b); print('t',t/t[4]); print('eq',e)
