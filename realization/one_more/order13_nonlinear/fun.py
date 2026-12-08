"""Order 13, 22 stages, all trees: reduced system in terms of rows and functionals (double precision, complex-step derivatives).
Split 11 | 11.  Left end: Z = {2,3,4,6}, W_L = {1,5,7,8,9,10,11}, type A with stage 7 of type II.  Right end (reflected): type A, stage 7' of type I.
Unknowns X (15): p=c7/a, q=c8/a, a, r10=c10/a, r11=c11/a, s11, C=c', k1, v1 (ka = C k1 - 1, v = C v1: removes the zero C = 0), th (angle of phi10'), c6', c9', r2, r3, rs.
Equations: E2 (3: phi9' kills V), E3 (4: strictly lower triangular middle), E4 (trees)."""
import numpy as np
from math import factorial as ff
K=np.arange(1,7)
NAMES='p q a r10 r11 s11 C k1 v1 th c6 c9 r2 r3 rs'.split()
BE=np.array([[ff(i)*ff(j)/ff(i+j+1) for j in range(14)] for i in range(14)])      # int (1-x)^i x^j
solve=np.linalg.solve
def t7f(p): return 10*p**3-15*p**4+6*p**5
def t8(p,q):
    k=np.arange(1,5); rho=(k-1.)+0*p; rho[0]=1/p-1
    M=np.array([np.ones(4)+0*p,rho,p**k-t7f(p),1./(k+1)+0*p]).T
    return solve(M,q**(k+1)/(k+1))[3]
kk=np.arange(2,6)
def mat(c,Z): return np.concatenate([np.array([(kk+1)*r[kk-1]-c*kk*r[kk-2] for r in Z]),-np.array([r[kk-1] for r in Z])]).T
def fin(co,c,Z):
    m=len(Z); f=np.zeros(6,co.dtype); f[1:]=K[1:]*(co[:m]@Z)[:5]; f[0]=(f[1]-co[m:]@Z[:,0])/c; return f
def c9f(Z):
    """stage 9: phi9 J = z7, phi9 (tau-r9) = b7 z7 + b8 z8, degrees 2..5: linear in (r9,b7,b8); the fourth equation is dependent"""
    M=np.array([kk*Z[0][kk-2],Z[0][kk-1],Z[1][kk-1]]).T; rh=(kk+1)*Z[0][kk-1]; x=solve(M[:3],rh[:3]); left.res=abs(M[3]@x-rh[3])/np.sqrt(np.sum(np.abs(M[3]*x)**2)); return x
def left(p,q,r10,r11,s11):
    """functionals on tau^1..tau^6 (tau = t/a), rows on stages 5,7,8,9,10,11, values t"""
    ty=np.result_type(p,q,r10,r11,s11,float)
    Z=[p**K-t7f(p),q**K-t8(p,q)]; R=[np.array([-t7f(p),1,0,0,0,0],ty),np.array([-t8(p,q),0,1,0,0,0],ty)]; t=np.zeros(6,ty); t[:3]=1,t7f(p),t8(p,q)
    x9=c9f(Z); nod=np.array([1,p,q,x9[0],r10,r11],ty)
    for i in (3,4,5):
        c=nod[i]; Za=np.array(Z); M=mat(c,Za); m=len(Z)
        # unknowns co (2m): coefficient of phi_j in phi J fixed to remove multiples of phi_j
        if i==3: co=np.array([1,0,x9[1],x9[2]],ty)
        elif i==4:            # solutions: 2-dim, contains phi9 (with co = (co9,0,co9',c9-c)); take co[0]=0, co[2]=1 (coefficient of z7 and of phi9 in phi J)
            co=np.zeros(6,ty); co[2]=1; J=[1,3,4,5]; co[J]=solve(M[:,J],-M[:,2])
        else:                 # 4-dim, remove phi9, phi10: co[0]=co[1]=0 ; co[2]=cos, co[3]=sin
            co=np.zeros(8,ty); co[2]=np.cos(s11); co[3]=np.sin(s11); J=[4,5,6,7]; co[J]=solve(M[:,J],-M[:,2]*co[2]-M[:,3]*co[3])
        f=fin(co,c,Za); r=co[m:]@np.array(R); row=np.zeros(6,ty); row[:i]=r[:i]/(nod[:i]-c); row[i]=(f[0]-row[:i]@nod[:i])/c
        t[i]=-(row[:i]@t[:i])/row[i]; Z.append(f); R.append(row)
    return nod,t,np.array(Z),np.array(R)
def ker(M):
    """kernel of a k x n matrix, by solving for the first k columns"""
    k,n=M.shape; X=solve(M[:,:k],-M[:,k:]); return np.concatenate([X.T,np.eye(n-k)],1)
G66=BE[1:7,1:7].T        # <s^i x^k>
def VR(Phi,a):
    """basis (3 x 6, coefficients of s^1..s^6) of the weights of phi9, phi10, phi11"""
    return solve(G66.astype(Phi.dtype),(Phi*a**K).T).T
def dd(m,c,n=6):
    k=np.arange(1,n+1); co=np.ones(n); 
    for j in range(m): co=co*(k-j)
    e=np.maximum(k-m,0); return co*c**e
def sc(v): return v/np.sqrt(np.sum(np.abs(v)**2))
def mid(V,C,ka,v):
    """E2, E3 and the functionals phi10', phi11' """
    ty=V.dtype; V=np.array([sc(x) for x in V]); d1=np.eye(6)[0]; d2=2*np.eye(6)[1]; f9=dd(2,C)+ka*d2+v*d1; z7=dd(1,C)+ka*d1
    g9=(dd(2,C)-d2)/C+(ka+1)/C*d2+v/C*d1; E2=V@g9/np.sqrt(np.sum(np.abs(g9)**2))
    Phi=ker(V)                         # 3 functionals, unit at degrees 4,5,6.  complement of phi9' : rows 1, 2 minus multiples of row 3
    Psi=Phi[:2]
    N=ker(np.array([z7,dd(2,C),ka*d2+v*d1])[:,[1,3,4,0,2]].astype(ty))      # solve for the coefficients of s^2, s^4, s^5
    N=N[:,[3,0,4,1,2]]
    # Psi must be reduced modulo phi9' only: the kernel N handles this, since phi9' kills N (degree<=5) but not J N, t N -> subtract
    I=Psi[:,:5]@N.T; J=Psi[:,1:]@(N/np.arange(2,7)).T; T=Psi[:,1:]@N.T
    MJ=solve(I.T,J.T).T; MT=solve(I.T,T.T).T; return E2,Psi,N,MJ,MT,f9,z7
def E3f(MJ,MT,th):
    """n = (cos th, sin th): phi10' = n Psi.  n MJ = 0 (2), tr MJ = 0, n MT parallel to n: together MJ strictly lower, MT lower triangular in the basis phi10', phi11' """
    n=np.array([np.cos(th),np.sin(th)]); w=n@MT; return np.concatenate([n@MJ,[np.trace(MJ),w[0]*n[1]-w[1]*n[0]]]),n
def E_join(X,full=False):
    p,q,a,r10,r11,s11,C,k1,v1,th=X[:10]; ka=C*k1-1; v=C*v1; nod,t,Z,R=left(p,q,r10,r11,s11); V=VR(Z[2:],a); E2,Psi,N,MJ,MT,f9,z7=mid(V,C,ka,v); E3,n=E3f(MJ,MT,th)
    r=np.concatenate([E2,E3]); return (r,nod,t,Z,R,V,Psi,N,MJ,MT,f9,z7,n) if full else r
def orth(V):
    """orthonormal rows; the transformation uses only the real part (constant under complex steps)"""
    R=np.linalg.qr(V.real.T)[1]; return solve(R.T.astype(V.dtype),V)
def cubic(V):
    """(E2 determinant)/const as a cubic polynomial in C: coefficients of C^0..C^3"""
    d=lambda j:np.linalg.det(np.array([V[:,j],V[:,1],V[:,0]])); return np.array([6*d(2),12*d(3),20*d(4),30*d(5)])
def Croots(L):
    nod,t,Z,R=left(L[0],L[1],*L[3:6]); co=cubic(orth(VR(Z[2:],L[2]))); r=np.roots(co[::-1]); return np.sort(r[np.abs(r.imag)<1e-9*(1+np.abs(r))].real)
def red(L,Cref,full=False):
    """three invariants of the middle: tr MJ, tr MJ^2, tr MJ MT; C = root of the cubic near Cref"""
    p,q,a,r10,r11,s11=L; nod,t,Z,R=left(p,q,r10,r11,s11); V=orth(VR(Z[2:],a)); co=cubic(V); C=Cref
    for _ in range(8): C=C-(co[0]+C*(co[1]+C*(co[2]+C*co[3])))/(co[1]+C*(2*co[2]+3*C*co[3]))
    g=np.array([0*C,0*C,6+0*C,12*C,20*C*C,30*C**3]); M=np.array([V[:,1]*2,V[:,0]]).T; w=-V@g; MH=M.real.T      # consistent 3 x 2 system
    kv=solve(MH@M,MH@w); k1,v1=kv; ka=C*k1-1; v=C*v1
    E2,Psi,N,MJ,MT,f9,z7=mid(V,C,ka,v); r=np.array([np.trace(MJ),np.trace(MJ@MJ),np.trace(MJ@MT)])
    return (r,np.array([C,k1,v1]),dict(nod=nod,t=t,R=R,Psi=Psi,MJ=MJ,MT=MT,f9=f9,z7=z7,E2=E2)) if full else r
def right(C,ka,v,c6,c9,r2,r3,rs,f10,f11,c10,c11,check=None):
    """rows on the reflected stages 2..11 that annihilate F'_5: z7', z8', phi9', phi10', phi11'; also m', nodes, functionals"""
    ty=np.result_type(C,ka,v,c6,c9,r2,r3,rs,f10.dtype,float); c7=C/(1-ka/(C/c6-1)); c8=C/(1-c9/(C-c9)*ka); c2,c3=r2*C,r3*C
    nod=np.array([c2,c3,C,C,c6,c7,c8,c9,c10,c11],ty); d1=np.eye(6)[0]; d2=2*np.eye(6)[1]; row=lambda:np.zeros(10,ty)
    k=np.arange(1,4); V3=solve(np.array([c2**k,c3**k,C**k]).T,C**(k+1)/(k+1)); k=np.arange(1,3); W2=solve(np.array([c2**k,c3**k]).T,C**(k+2)/((k+1)*(k+2)))
    w=row(); w[:2]=W2; vv=row(); vv[:3]=V3; u4=row(); u4[2]=rs; u4[3]=1-rs
    fu4=C**K; fv=C**(K+1)/(K+1); mu=C/c6-1; f6=dd(1,C)-C**K/C+mu*d1; res=[]
    def newrow(f,c,i,funs,rows,n):
        rhs=f[1:n+1]-c*f[:n]; M=np.array([g[:n] for g in funs]).T.astype(ty); m=len(funs); H=np.linalg.qr(M.real)[0].T; co=solve(H@M,H@rhs); res.append(np.abs(M@co-rhs).max()/np.abs(rhs).max())
        r=row(); x=co@np.array(rows); r[:i]=x[:i]/(nod[:i]-c); r[i]=(f[0]-r[:i]@nod[:i])/c; return r,co
    r6,_=newrow(f6,c6,4,[fu4,fv],[u4,vv],3)
    z7=dd(1,C)+ka*d1; r7,_=newrow(z7,c7,5,[fu4,f6],[u4,r6],4)
    sg=-c9/(C-c9); z8=dd(2,C)+sg*(ka*d2+v*d1); r8,_=newrow(z8,c8,6,[z7,fu4,f6],[r7,u4,r6],4)
    f9=dd(2,C)+ka*d2+v*d1; r9,_=newrow(f9,c9,7,[z7,z8],[r7,r8],5)
    r10,_=newrow(f10,c10,8,[z7,z8,f9],[r7,r8,r9],5)
    r11,_=newrow(f11,c11,9,[z7,z8,f9,f10],[r7,r8,r9,r10],5)
    # m' : killed by w, v, u4, rho6 and the five rows
    m=row(); m[0]=1
    for i,rr in ((1,w),(2,vv),(3,u4),(4,r6),(5,r7),(6,r8),(7,r9),(8,r10),(9,r11)): m[i]=-(rr[:i]@m[:i])/rr[i]
    return nod,np.array([r7,r8,r9,r10,r11]),np.array([z7,z8,f9,f10,f11]),m,res,(w,vv,u4,r6)
def alldata(Y,Cref):
    """Y = (L, c6, c9, r2, r3, rs); the generalized tableau in the form: left stages W_L with eta = 1, right stages with eta = z2, b2 = 1"""
    L=Y[:6]; c6,c9,r2,r3,rs=Y[6:]; r,(C,k1,v1),D0=red(L,Cref,True); ka=C*k1-1; v=C*v1; a=L[2]; nod,t,R,Psi,MJ,MT=[D0[k] for k in ('nod','t','R','Psi','MJ','MT')]; ty=np.result_type(Y.dtype,float)
    n=np.array([MJ[1,0],-MJ[0,0]]); n=n/np.sqrt(np.sum(n.real**2)); f10=n@Psi; c10=(n@MT)@n/(n@n); c11=MT[0,0]+MT[1,1]-c10; f11=np.array([-n[1],n[0]])@Psi
    nodR,RR,FR,m,res,ops=right(C,ka,v,c6,c9,r2,r3,rs,sc(f10),sc(f11),c10,c11)
    # e_i = P_i(c') + f, f in F'_5 ; i = 1', 2'..11'
    M5=FR[:,:5]; rhs=np.concatenate([-RR.sum(1)[:,None],RR],1); P=solve(M5,rhs).T      # 11 x 5, coefficients of s^1..s^5
    P=np.concatenate([np.zeros((11,1),ty),P],1); P[0,0]=1
    y=1-np.concatenate([[0],nodR]); cL=np.concatenate([[0],a*nod]); tL=np.concatenate([[0],t])
    MM=np.array([cL**k for k in range(6)]+[tL])                      # 7 x 7
    rh=np.array([[P[i]@(BE[:6,k+1]-y[i]*BE[:6,k]) for k in range(6)]+[0] for i in range(11)]).T
    Y=solve(MM,rh).T; rho=Y/(cL[None,:]-y[:,None]); z2=P@BE[:6,0]-rho.sum(1); b1=rho.sum(0)
    mR=np.concatenate([[0],m]); return dict(r=r,C=C,cL=cL,tL=tL,RL=R,y=y,rho=rho,z2=z2,b1=b1,m=mR,res=res,P=P,nodR=nodR,RR=RR,FR=FR,ops=ops,c10=c10,c11=c11)
def trees(D,norm=True):
    """E4: b t e_j (5 of 6), b h^2, m^ t^2; each divided by the root of the sum of squares of its terms"""
    rho,z2,b1,t=D['rho'],D['z2'],D['b1'],D['tL']; t2=-rho@t; S=lambda x:np.sqrt(np.sum(np.abs(x)**2))
    Q=np.concatenate([(b1*t)[None,:],-(rho*(t2/z2)[:,None])],0)[:,1:]; q=Q.sum(0); qs=np.sqrt((np.abs(Q)**2).sum(0))
    h=np.zeros(6,t.dtype); h[2]=1
    for i in (3,4,5): h[i]=-(D['RL'][i-1][:i]@h[:i])/D['RL'][i-1][i]
    h=np.concatenate([[0],h]); h2=-rho@h; hh=np.concatenate([b1*h*h,h2*h2/z2]); mt=np.concatenate([(D['m']@rho)*t*t,D['m']*t2*t2/z2])
    return (q/qs if norm else q),(hh.sum()/S(hh) if norm else hh.sum()),(mt.sum()/S(mt) if norm else mt.sum()),q,h
def Fall(Y,Cref,drop=0):
    D=alldata(Y,Cref); q,hh,mt,_,_=trees(D); return np.concatenate([D['r'],np.delete(q,drop),[hh,mt]])
def jac(f,X):
    h=1e-30; J=[]
    for j in range(len(X)):
        Y=X.astype(complex); Y[j]+=1j*h; J.append(f(Y).imag/h)
    return np.array(J).T
def treesB(D):
    """equivalent equations: the column T of the values of t at the right stages is in F'_5: T(1') = 0 and five rows (6 equations, rank 5); b h^2; m^ t^2"""
    rho,z2,b1,t=D['rho'],D['z2'],D['b1'],D['tL']; mx=lambda v:np.abs(v).max(); T=-(rho@t)/z2; s=max(mx(T),mx(t)); T=T/s; t=t/s
    RR=D['RR']; e=RR@T[1:]/np.sqrt((np.abs(RR)**2).sum(1))
    h=np.zeros(6,t.dtype); R=D['RL']; a=D['cL'][1:]
    h[2]=1
    for i in (3,4,5): h[i]=-(R[i-1][:i]@h[:i])/R[i-1][i]
    h=np.concatenate([[0],h]); H=-(rho@h)/z2; 
    # remove the components along t, ct (least squares, frozen coefficients) so that h is the smallest representative
    c=D['cL']; y=D['y']; B=np.array([np.concatenate([t,T]),np.concatenate([c*t,y*T])]).T.real; co=np.linalg.lstsq(B,np.concatenate([h,H]).real,rcond=None)[0]
    h=h-co[0]*t-co[1]*c*t; H=H-co[0]*T-co[1]*y*T; s=max(mx(h),mx(H)); h=h/s; H=H/s
    m=D['m']; mph=m*z2; ml=m@rho; s=max(mx(mph),mx(ml))
    return np.concatenate([[T[0]],e,[b1@h**2+z2@H**2,(ml@t**2+mph@T**2)/s]])
def treesC(D):
    """as treesB, normalized by the weights: sum |b| t^2 = sum |b| h^2 = 1, rows with sum r_i^2/|b_i| = 1"""
    rho,z2,b1,t=D['rho'],D['z2'],D['b1'],D['tL']; T=-(rho@t)/z2; w1=np.abs(b1);w2=np.abs(z2); s=np.sqrt(w1@np.abs(t)**2+w2@np.abs(T)**2); t=t/s; T=T/s
    RR=D['RR']; e=RR@T[1:]/np.sqrt((np.abs(RR)**2/w2[1:]).sum(1)); R=D['RL']; h=np.zeros(6,t.dtype); h[2]=1
    for i in (3,4,5): h[i]=-(R[i-1][:i]@h[:i])/R[i-1][i]
    h=np.concatenate([[0],h]); H=-(rho@h)/z2; c=D['cL']; y=D['y']; W=np.sqrt(np.concatenate([w1,w2])); B=np.array([np.concatenate([t,T]),np.concatenate([c*t,y*T])]).T.real
    co=np.linalg.lstsq(B*W[:,None],np.concatenate([h,H]).real*W,rcond=None)[0]
    h=h-co[0]*t-co[1]*c*t; H=H-co[0]*T-co[1]*y*T; s=np.sqrt(w1@np.abs(h)**2+w2@np.abs(H)**2); h=h/s; H=H/s
    ml=D['m']@rho; mt=np.concatenate([ml*t*t,D['m']*z2*T*T]); return np.concatenate([[T[0]*np.sqrt(w2[0])],e,[b1@h**2+z2@H**2,mt.sum()/np.abs(mt).sum()]])
