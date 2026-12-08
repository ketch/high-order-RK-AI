"""Order 14, right end F2: refinement in mpmath and the tableau (the join is copied from build.py of ../order14_nonlinear2)."""
import sys,os
D_=os.path.dirname(os.path.abspath(__file__)); N14=D_+'/n14' if os.path.isdir(D_+'/n14') else D_+'/../order14_nonlinear2'; sys.path.insert(0,N14); sys.path.insert(0,D_)
import rhmp as H, linhp as L, build as B, linF2_lib as LL, numpy as np
from mpmath import mp,mpf,sqrt,matrix
exec(compile(open(D_+'/rhF2_src.py').read(),'rhF2_src.py','exec'),H.__dict__)
def res9(X):
    m,c=X[:2]; b=LL.bofm(m); a=m*b; om=[x/c**i for i,x in enumerate(LL.polJ(LL.v0(a,b)))]; return [sum(x*c**i for i,x in enumerate(LL.kpoly(a,b)))]+L.leftres(L.moments(om),*X[2:])
def wroots(a,b,c):
    v=H.zeros(8); v[:6]=LL.v0(a,b); om=H.pJ(v); Q=[om,H.pJ(om),H.pS(om),np.array([LL.KP[j]*c**j for j in range(8)],dtype=object),v,H.pS(v)]; M=H.zeros((7,7)); r=H.zeros((7,2)); r[4,0]=mpf(1); r[5,1]=mpf(1); ssv=H.pS(H.pS(v))
    for i in range(6): M[i]=Q[i][1:]
    for k in range(7): M[6,k]=mpf(1+k%3)/(k+1)
    X=H.solve(M,r); p1,p2=ssv[1:].dot(X); D=sqrt(p2*p2+4*p1); return (p2+D)/2,(p2-D)/2
def setup(Y):
    m,c,w3,w0,wp,w1,w2,d,k=Y; b=LL.bofm(m); a=m*b; w,wb=wroots(a,b,c); om=[x/c**i for i,x in enumerate(LL.polJ(LL.v0(a,b)))]; nu=L.moments(om); x,t=H.leftdata(nu,w3,w0,wp,w1,w2); return dict(c=c,w=w,wb=wb,nu=nu,x=x,t=t,cst=H.constF2(a,b,c,w,wb))
def core(h,S): A,c,R,F,O=H.rhalfF2(np.array(h,dtype=object),S['c'],S['w'],S['wb'],S['cst']); return (A,c,R,F)+tuple(H.joindata(c,R,F,S['x'],S['t']))
def eqs(h,S):
    """T_1, T_2 at stage 1', D_ij = 0 eliminated as in F2.py; X; phi_10"""
    A,c,R,F,rho,eta,T,f=core(h,S); o,d0,d1,fa=H.quad(1-S['c'],S['x'],S['t'],c,rho,eta,T,10,True); s=sqrt(d0*d0+d1*d1); d0/=s; d1/=s; n0,n1=-d1,d0
    return [T[0,0],T[1,0],n0*n0*o[0]+2*n0*n1*o[1]+n1*n1*o[2],d0*n0*o[0]+(d0*n1+d1*n0)*o[1]+d1*n1*o[2]],-(d0*d0*o[0]+2*d0*d1*o[1]+d1*d1*o[2])/(fa*s*s),(eta,T,c,rho)
def mixings(h,S):
    """th10 (stages 10', 11') from X; then th (stages 4', 5') from S_11 = 0"""
    e,X,(eta,T,c,rho)=eqs(h,S); ph=(eta[9]-1/X)/eta[10]; t10=ph/(1+ph); e2=H.mix(eta,10,t10); T2=H.zeros((2,13)); T2[0]=H.mix(T[0],10,t10); T2[1]=H.mix(T[1],10,t10)
    o,d0,d1,f=H.quad(1-S['c'],S['x'],S['t'],c,rho,e2,T2,4,False); X4=-o[0]/(d0*d0); r=[o[0]+X4*d0*d0,o[1]+X4*d0*d1,o[2]+X4*d1*d1]; ph=(e2[3]-1/X4)/e2[4]; return t10,ph/(1+ph),max(abs(v) for v in r)/max(abs(v) for v in o)
def tableau(Y,h,t10,th,al=None):
    S=setup(Y); al=al or mpf(1)/3; on=mpf(1); Y9=list(Y); A1,c1,RL,FL=B.lefthalf([Y[1],0]+Y9[2:],S,al); Ar,cr,R,F,rho,eta,T,f=core(h,S); x,t=S['x'],S['t']; W=[0,7,8,9,10,11]; V=H.zeros((6,6))
    for j in range(6):
        for k in range(4): V[k,j]=x[j]**k
        V[4,j]=t[0,j]; V[5,j]=t[1,j]
    rows=[]
    for i in range(13):
        q=H.zeros(7)
        for j in range(6): q[j+1]+=f[j,i]/(j+1)
        for k in range(13): q[:6]-=Ar[k,i]*f[:,k]
        rows.append(q)
    u0=H.zeros(7); u0[0]=on
    for i in range(13): u0[:6]-=f[:,i]
    rows.append(u0); G=H.zeros((6,14))
    for i,q in enumerate(rows):
        for k in range(4): G[k,i]=sum(q[j]*H.BE[j,k] for j in range(7))
    g=H.solve(V,G); rF=H.zeros((13,12))
    for q,j in enumerate(W): rF[:,j]=rho[:,q]
    A21=H.zeros((13,12))
    for i in range(13):
        for q,j in enumerate(W): A21[i,j]+=g[q,i]
        for k in range(13): A21[i]+=Ar[k,i]*rF[k]
        for l in range(12): A21[i]-=rF[i,l]*A1[l]
    b1=H.zeros(12)
    for q,j in enumerate(W): b1[j]=g[q,13]
    for i in range(13): b1+=rF[i]
    S5=H.zeros((13,13)); Si=H.zeros((13,13))
    for i in range(13): S5[i,i]=on; Si[i,i]=on
    for p,s in ((4,th),(10,t10)): S5[p,p]=1-s; S5[p,p-1]=s; Si[p,p]=1/(1-s); Si[p,p-1]=-s/(1-s)
    Am=S5.dot(Ar).dot(Si); e2=eta.dot(Si); A21=Si.T.dot(A21); n=25; A=H.zeros((n,n)); A[:12,:12]=A1; et=[on]*12+[e2[12-i] for i in range(13)]; b=list(b1)+[on]*13
    for i in range(13):
        A[12+i,:12]=A21[12-i]
        for j in range(13): A[12+i,12+j]=Am[12-j,12-i]
    return [[A[i,j]*et[j]/et[i] for j in range(i)] for i in range(n)],[p*q for p,q in zip(b,et)],list(c1)+[1-cr[12-i] for i in range(13)]
