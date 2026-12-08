"""numba version of fun.py (red, alldata, treesC).  All arrays complex; derivatives by complex steps of size 1e-30."""
import numpy as np, numba as nb
from math import factorial as ff
BEc=np.array([[ff(i)*ff(j)/ff(i+j+1) for j in range(14)] for i in range(14)]).astype(complex)
G66i=np.linalg.inv(BEc[1:7,1:7].T.real).astype(complex)
K=np.arange(1,7).astype(np.float64)
CHOL=np.linalg.cholesky(np.array([[1/(i+j+1) for j in range(6)] for i in range(6)])).T.astype(complex).copy()
c128=nb.complex128
def J(f): return nb.njit(cache=True,fastmath=False)(f)
@J
def sol(A,b): return np.linalg.solve(A,b)
@J
def pw(x):
    r=np.empty(6,np.complex128); v=x
    for k in range(6): r[k]=v; v=v*x
    return r
@J
def leftf(p,q,r10,r11,s11):
    t7=10*p**3-15*p**4+6*p**5; M=np.zeros((4,4),np.complex128); rh=np.zeros(4,np.complex128); P=pw(p);Q=pw(q)
    for k in range(1,5): M[k-1,0]=1; M[k-1,1]=(k-1.) if k>1 else 1/p-1; M[k-1,2]=P[k-1]-t7; M[k-1,3]=1./(k+1); rh[k-1]=Q[k]/(k+1)
    t8=sol(M,rh)[3]; Z=np.zeros((5,6),np.complex128); Z[0]=P-t7; Z[1]=Q-t8; R=np.zeros((5,6),np.complex128); R[0,0]=-t7;R[0,1]=1;R[1,0]=-t8;R[1,2]=1
    t=np.zeros(6,np.complex128); t[0]=1;t[1]=t7;t[2]=t8; M3=np.zeros((3,3),np.complex128); r3=np.zeros(3,np.complex128)
    for a in range(3): k=a+2; M3[a,0]=k*Z[0,k-2]; M3[a,1]=Z[0,k-1]; M3[a,2]=Z[1,k-1]; r3[a]=(k+1)*Z[0,k-1]
    x9=sol(M3,r3); nod=np.array([1+0j,p,q,x9[0],r10,r11])
    for i in range(3,6):
        c=nod[i]; m=i-1; co=np.zeros(2*m,np.complex128); M=np.zeros((4,2*m),np.complex128)
        for a in range(4):
            k=a+2
            for j in range(m): M[a,j]=(k+1)*Z[j,k-1]-c*k*Z[j,k-2]; M[a,m+j]=-Z[j,k-1]
        if i==3: co[0]=1; co[2]=x9[1]; co[3]=x9[2]
        else:
            if i==4: co[2]=1; Jx=np.array([1,3,4,5])
            else: co[2]=np.cos(s11); co[3]=np.sin(s11); Jx=np.array([4,5,6,7])
            S=np.zeros((4,4),np.complex128); rh4=np.zeros(4,np.complex128)
            for a in range(4):
                for b in range(4): S[a,b]=M[a,Jx[b]]
                for b in range(2*m): rh4[a]-=M[a,b]*co[b]
            x=sol(S,rh4)
            for b in range(4): co[Jx[b]]=x[b]
        f=np.zeros(6,np.complex128)
        for k in range(1,6):
            for j in range(m): f[k]+=(k+1)*co[j]*Z[j,k-1]
        s=f[1]
        for j in range(m): s-=co[m+j]*Z[j,0]
        f[0]=s/c; w=f[0]; tt=0j
        for l in range(i):
            v=0j
            for j in range(m): v+=co[m+j]*R[j,l]
            R[i-1,l]=v/(nod[l]-c); w-=R[i-1,l]*nod[l]; tt+=R[i-1,l]*t[l]
        R[i-1,i]=w/c; t[i]=-tt/R[i-1,i]; Z[i-1]=f
    return nod,t,Z,R
@J
def det3(a,b,c): return a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0])
@J
def Vf(Z,a):
    P=np.zeros((6,3),np.complex128); v=pw(a)
    for i in range(3):
        for k in range(6): P[k,i]=Z[2+i,k]*v[k]
    V=(G66i@P).T.copy(); Rr=np.linalg.qr(V.real.T.copy())[1]; return np.linalg.solve(Rr.T.copy().astype(np.complex128),V)
@J
def cub(V):
    a=V[:,1].copy(); b=V[:,0].copy(); return np.array([6*det3(V[:,2].copy(),a,b),12*det3(V[:,3].copy(),a,b),20*det3(V[:,4].copy(),a,b),30*det3(V[:,5].copy(),a,b)])
@J
def ls(M,rhs):
    Q=np.linalg.qr(M.real.copy())[0].T.copy().astype(np.complex128); return sol(Q@M,Q@rhs)
@J
def D1(C): return np.array([1+0j,2*C,3*C**2,4*C**3,5*C**4,6*C**5])
@J
def D2(C): return np.array([0j,2+0j,6*C,12*C**2,20*C**3,30*C**4])
@J
def redf(L,Cref):
    nod,t,Z,R=leftf(L[0],L[1],L[3],L[4],L[5]); V=Vf(Z,L[2]); co=cub(V); C=Cref+0j
    for _ in range(8): C=C-(co[0]+C*(co[1]+C*(co[2]+C*co[3])))/(co[1]+C*(2*co[2]+3*C*co[3]))
    M=np.empty((3,2),np.complex128); M[:,0]=2*V[:,1]; M[:,1]=V[:,0]; g=np.array([0j,0j,6+0j,12*C,20*C*C,30*C**3]); kv=ls(M,-(V@g)); ka=C*kv[0]-1; v=C*kv[1]
    # kernel of V: functionals, unit at degrees 4,5 (rows 0,1), degree 6 -> 0
    X=sol(V[:,:3].copy(),-V[:,3:].copy()); Psi=np.zeros((2,6),np.complex128)
    for i in range(2):
        Psi[i,3+i]=1
        for j in range(3): Psi[i,j]=X[j,i]
    z7=D1(C); z7[0]+=ka; d2=D2(C); z3=np.zeros(6,np.complex128); z3[1]=2*ka; z3[0]=v
    A=np.empty((3,3),np.complex128); B=np.empty((3,2),np.complex128); a1=(1,3,4); a0=(0,2)
    for j in range(3): A[0,j]=z7[a1[j]];A[1,j]=d2[a1[j]];A[2,j]=z3[a1[j]]
    for j in range(2): B[0,j]=-z7[a0[j]];B[1,j]=-d2[a0[j]];B[2,j]=-z3[a0[j]]
    Y=sol(A,B); N=np.zeros((2,5),np.complex128)
    for i in range(2):
        N[i,a0[i]]=1
        for j in range(3): N[i,a1[j]]=Y[j,i]
    I=np.zeros((2,2),np.complex128);Jm=I.copy();T=I.copy()
    for a in range(2):
        for b in range(2):
            for k in range(5): I[a,b]+=Psi[a,k]*N[b,k]; Jm[a,b]+=Psi[a,k+1]*N[b,k]/(k+2); T[a,b]+=Psi[a,k+1]*N[b,k]
    d=I[0,0]*I[1,1]-I[0,1]*I[1,0]; Ii=np.array([[I[1,1],-I[0,1]],[-I[1,0],I[0,0]]])/d; MJ=Jm@Ii; MT=T@Ii
    r=np.array([MJ[0,0]+MJ[1,1],MJ[0,0]**2+2*MJ[0,1]*MJ[1,0]+MJ[1,1]**2,MJ[0,0]*MT[0,0]+MJ[0,1]*MT[1,0]+MJ[1,0]*MT[0,1]+MJ[1,1]*MT[1,1]])
    return r,C,ka,v,nod,t,R,Psi,MJ,MT
@J
def newrow(f,c,i,F,Rw,n,nod):
    """row of reflected stage index i (0 = stage 2') with functional f; F, Rw: functionals and rows with f(t-c) = combination on degrees 1..n"""
    m=F.shape[0]; M=F[:,:n].T.copy(); co=ls(M,f[1:n+1]-c*f[:n]); r=np.zeros(10,np.complex128); w=f[0]
    for l in range(i):
        v=0j
        for j in range(m): v+=co[j]*Rw[j,l]
        r[l]=v/(nod[l]-c); w-=r[l]*nod[l]
    r[i]=w/c; return r
@J
def rightf(C,ka,v,c6,c9,r2,r3,rs,f10,f11,c10,c11):
    c7=C/(1-ka/(C/c6-1)); c8=C/(1-c9/(C-c9)*ka); c2=r2*C;c3=r3*C; nod=np.array([c2,c3,C,C,c6,c7,c8,c9,c10,c11]); pC=pw(C)
    A=np.empty((3,3),np.complex128); b=np.empty(3,np.complex128); B=np.empty((2,2),np.complex128); e=np.empty(2,np.complex128); x2=pw(c2);x3=pw(c3)
    for k in range(3): A[k,0]=x2[k];A[k,1]=x3[k];A[k,2]=pC[k]; b[k]=pC[k+1]/(k+2)
    for k in range(2): B[k,0]=x2[k];B[k,1]=x3[k]; e[k]=pC[k+2]/((k+2)*(k+3))
    V3=sol(A,b); W2=sol(B,e); Rw=np.zeros((9,10),np.complex128); F=np.zeros((9,6),np.complex128)      # 0 w,1 v,2 u4,3 r6,4 r7,5 r8,6 r9,7 r10,8 r11
    Rw[0,:2]=W2; Rw[1,:3]=V3; Rw[2,2]=rs; Rw[2,3]=1-rs; F[2]=pC
    for k in range(6): F[1,k]=pC[k]*C/(k+2)
    F[3]=D1(C)-pC/C; F[3,0]+=C/c6-1
    Rw[3]=newrow(F[3],c6,4,F[1:3],Rw[1:3],3,nod)
    F[4]=D1(C); F[4,0]+=ka; Rw[4]=newrow(F[4],c7,5,F[2:4],Rw[2:4],4,nod)
    sg=-c9/(C-c9); F[5]=D2(C); F[5,1]+=2*sg*ka; F[5,0]+=sg*v; Rw[5]=newrow(F[5],c8,6,F[2:5],Rw[2:5],4,nod)
    F[6]=D2(C); F[6,1]+=2*ka; F[6,0]+=v; Rw[6]=newrow(F[6],c9,7,F[4:6],Rw[4:6],5,nod)
    F[7]=f10; Rw[7]=newrow(f10,c10,8,F[4:7],Rw[4:7],5,nod); F[8]=f11; Rw[8]=newrow(f11,c11,9,F[4:8],Rw[4:8],5,nod)
    m=np.zeros(10,np.complex128); m[0]=1
    for i in range(1,10):
        s=0j
        for j in range(i): s+=Rw[i-1,j]*m[j]
        m[i]=-s/Rw[i-1,i]
    return nod,Rw,F,m
@J
def data(Y,Cref):
    r,C,ka,v,nL,t,RL,Psi,MJ,MT=redf(Y[:6],Cref); a=Y[2]
    n0=MJ[1,0]; n1=-MJ[0,0]; s=np.sqrt(n0.real**2+n1.real**2); n0/=s;n1/=s; f10=n0*Psi[0]+n1*Psi[1]; f11=-n1*Psi[0]+n0*Psi[1]
    w0=n0*MT[0,0]+n1*MT[1,0]; w1=n0*MT[0,1]+n1*MT[1,1]; c10=(w0*n0+w1*n1)/(n0*n0+n1*n1); c11=MT[0,0]+MT[1,1]-c10
    f10=f10/np.abs(f10).max(); f11=f11/np.abs(f11).max()
    nR,Rw,F,m=rightf(C,ka,v,Y[6],Y[7],Y[8],Y[9],Y[10],f10,f11,c10,c11)
    rh=np.empty((5,11),np.complex128); rh[:,1:]=Rw[4:]
    for i in range(5): rh[i,0]=-Rw[4+i].sum()
    P5=sol(F[4:,:5].copy(),rh); P=np.zeros((11,6),np.complex128); P[0,0]=1
    for i in range(11):
        for k in range(5): P[i,k+1]=P5[k,i]
    y=np.empty(11,np.complex128); y[0]=1; y[1:]=1-nR; cL=np.zeros(7,np.complex128); cL[1:]=a*nL; tL=np.zeros(7,np.complex128); tL[1:]=t
    MM=np.ones((7,7),np.complex128); q=np.zeros((7,11),np.complex128)
    for k in range(1,6): MM[k]=MM[k-1]*cL
    MM[6]=tL
    for i in range(11):
        for k in range(6):
            for j in range(6): q[k,i]+=P[i,j]*(BEc[j,k+1]-y[i]*BEc[j,k])
    X=sol(MM,q); rho=np.empty((11,7),np.complex128); z2=np.empty(11,np.complex128)
    for i in range(11):
        s0=0j
        for j in range(6): s0+=P[i,j]*BEc[j,0]
        for j in range(7): rho[i,j]=X[j,i]/(cL[j]-y[i]); s0-=rho[i,j]
        z2[i]=s0
    b1=np.zeros(7,np.complex128)
    for j in range(7): b1[j]=rho[:,j].sum()
    mR=np.zeros(11,np.complex128); mR[1:]=m
    return r,C,cL,tL,RL,y,rho,z2,b1,mR,Rw[4:].copy(),P
@J
def ab(x): return x if x.real>=0 else -x
WF=.003       # floor of the weights in the row norms: a vanishing weight must not make the residual small
B0=.2          # weights in the norms: |b|/(1+|b|/B0), so that large b (merging nodes) does not make the residual small
@J
def cw(x): x=ab(x); return x/(1+x/B0)
@J
def residual(Y,Cref):
    """analytic in Y (also the normalizations), so complex steps give the exact derivative"""
    r,C,c,t,RL,y,rho,z2,b1,m,RR,P=data(Y,Cref); out=np.empty(11,np.complex128); out[:3]=r; w1=b1.copy(); w2=z2.copy()
    for j in range(7): w1[j]=cw(b1[j])
    for j in range(11): w2[j]=cw(z2[j])
    T=-(rho@t)/z2; s=np.sqrt((w1*t**2).sum()+(w2*T**2).sum()); t=t/s; T=T/s
    out[3]=T[0]*np.sqrt(w2[0]); Q=RR.copy()   # rows orthonormal for sum r_i^2/w_i (Gram-Schmidt, analytic)
    for k in range(4,-1,-1):
        for l in range(4,k,-1):
            a=0j
            for j in range(10): a+=Q[k,j]*Q[l,j]/(w2[j+1]+WF)
            for j in range(10): Q[k,j]-=a*Q[l,j]
        d=0j
        for j in range(10): d+=Q[k,j]**2/(w2[j+1]+WF)
        d=np.sqrt(d); a=0j
        for j in range(10): Q[k,j]/=d; a+=Q[k,j]*T[j+1]
        out[4+k]=a
    h=np.zeros(7,np.complex128); h[3]=1
    for i in range(3,6):
        a=0j
        for j in range(i): a+=RL[i-1,j]*h[j+1]
        h[i+1]=-a/RL[i-1,i]
    H=-(rho@h)/z2; ct=c*t; yT=y*T; a11=(w1*t*t).sum()+(w2*T*T).sum(); a12=(w1*t*ct).sum()+(w2*T*yT).sum(); a22=(w1*ct*ct).sum()+(w2*yT*yT).sum(); g1=(w1*t*h).sum()+(w2*T*H).sum(); g2=(w1*ct*h).sum()+(w2*yT*H).sum()
    d=a11*a22-a12*a12; e1=(g1*a22-g2*a12)/d; e2=(a11*g2-a12*g1)/d; h=h-e1*t-e2*ct; H=H-e1*T-e2*yT; s=(w1*h**2).sum()+(w2*H**2).sum()
    out[9]=((b1*h*h).sum()+(z2*H*H).sum())/s; u=0j; d=0j
    for j in range(7):
        a=0j
        for i in range(11): a+=m[i]*rho[i,j]
        u+=a*t[j]**2; d+=ab(a)*t[j]**2
    for i in range(11): a=m[i]*z2[i]; u+=a*T[i]**2; d+=ab(a)*T[i]**2
    out[10]=u/d
    x=np.empty(18); x[:7]=c.real; x[7:]=y.real; b=np.empty(18); b[:7]=np.abs(b1.real); b[7:]=np.abs(z2.real)
    return out,C,x,b
@J
def resjac(Y,Cref):
    n=len(Y); JJ=np.empty((11,n)); r=np.empty(11)
    for j in range(n):
        Z=Y.astype(np.complex128); Z[j]+=1e-30j; o=residual(Z,Cref)[0]; JJ[:,j]=o.imag*1e30
        if j==0: r[:]=o.real
    return r,JJ
@J
def redjac(L,Cref):
    JJ=np.empty((3,6)); r=np.empty(3)
    for j in range(6):
        Z=L.astype(np.complex128); Z[j]+=1e-30j; o=redf(Z,Cref)[0]; JJ[:,j]=o.imag*1e30
        if j==0: r[:]=o.real
    return r,JJ
@J
def retract(L,Cref,it=12,tol=1e-13):
    """Newton's method with minimal (relative) steps back to the join manifold; returns L, C, |r|"""
    C=Cref; nr=1e9
    for k in range(it):
        r,JJ=redjac(L,C+0j); n=np.sqrt((r*r).sum())
        if not np.isfinite(n) or (k>3 and n>.5*nr and n>1e-11): return L,C,n
        nr=n
        if n<tol: break
        D=1+np.abs(L); J1=JJ*D; G=J1@J1.T; d=-D*(J1.T@np.linalg.solve(G,r)); m=(np.abs(d)/D).max()
        if m>.2: d*=.2/m
        L=L+d; C=redf(L+0j,C+0j)[1].real
    return L,C,nr

@J
def sample(L,C,n,seed,G,nsel):
    """n random right parameter sets for a fixed join point; returns parameters and |residual - G| over out[3:3+nsel] (inf if outside wide bounds)"""
    np.random.seed(seed); Q=np.empty((n,5)); v=np.empty(n); Y=np.empty(11,np.complex128)
    for j in range(6): Y[j]=L[j]
    for i in range(n):
        Q[i,0]=np.random.uniform(-.5,1.5); Q[i,1]=np.random.uniform(-.5,1.5); Q[i,2]=np.random.uniform(-.8,1.5)/C; Q[i,3]=np.random.uniform(-.8,1.5)/C; Q[i,4]=np.tan(np.random.uniform(-1.5,1.5))
        for j in range(5): Y[6+j]=Q[i,j]
        v[i]=np.inf
        o,_,x,b=residual(Y,C+0j); s=0.
        for k in range(3,3+nsel): s+=(o[k].real-G[k])**2
        if np.isfinite(s) and b.max()<60 and b.min()>1e-6 and x.max()<3 and x.min()>-2:
            x[11]=100.; y=np.sort(x)
            if np.diff(y).min()>6e-3: v[i]=np.sqrt(s)
    return Q,v
@J
def stepE(Y,C):
    """relative length of the Gauss-Newton step for (E) in the 5 right parameters"""
    JJ=np.empty((6,5)); r=np.empty(6)
    for j in range(5):
        Z=Y.astype(np.complex128); Z[6+j]+=1e-30j; o=residual(Z,C+0j)[0]; 
        for k in range(6): JJ[k,j]=o[3+k].imag*1e30*(1+abs(Y[6+j])); r[k]=o[3+k].real
    U,s,V=np.linalg.svd(JJ,full_matrices=False); d=V.T@((U.T@r)/np.maximum(s,1e-12*s[0])); return np.sqrt((d*d).sum())
