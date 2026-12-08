# Reduced form of the six equations (NOTES.md, Section 5).  Needs rh_src.py.  X = (x6,x8,x10) in units of c; b1..b4: weights of the opening (row 5 of A).
# T_i at stage 1' = E_i(X) + b1 K_i(X), i = 1,2;   D_mn = C_mn(X) + sum_{j=2,3,4} b_j P_mn(X,u_j).   Rows r_s with last entry 1 (entries z_s not normalized).
@njit
def lino(vec,u,G,sc,x,t,out):
    """f = Minv vec at a stage with node u (units of sc): out = (T_1,T_2,eta, 6 entries rho - row(f))"""
    Minv,Vi=G; f=zeros(6)
    for j in range(6):
        for a in range(6): f[j]=f[j]+Minv[j,a]*vec[a]
    r1=zeros(4); r0=zeros(4); e=ONE*0
    for j in range(6):
        e=e+f[j]/(j+1)
        for k in range(4): r0[k]=r0[k]+f[j]*BE[j,k]; r1[k]=r1[k]+f[j]*(u*sc*BE[j,k]-BE[j+1,k])
    T1=ONE*0; T2=ONE*0
    for j in range(6):
        g=ONE*0; h=ONE*0
        for k in range(4): g=g+Vi[j,k]*r1[k]; h=h+Vi[j,k]*r0[k]
        rho=g/(x[j]-1+u*sc); e=e-rho; T1=T1-rho*t[0,j]; T2=T2-rho*t[1,j]; out[3+j]=rho-h
    out[0]=T1; out[1]=T2; out[2]=e
@njit
def prepare(X,sc,de,wa,wb,x,t):
    """nodes nd (units 1), coefficients S of sigma_s in terms of the rows (0: e_1, 1: e_5, 2: A_5, 3..10: stages 6..13, last entry 1), the two inverse matrices"""
    z1=jet(0*ONE,1,7); d1=jet(ONE,1,7); N7=d1+de*z1; N9=jet(ONE,2,7)+de*jet(0*ONE,2,7); phi=jet(ONE,3,7)+de*jet(0*ONE,3,7)+12*de*(de+1)*z1; th7=zeros(8); th9=zeros(8)
    for j in range(8): th7[j]=j*N7[j]; th9[j]=j*N9[j]
    nd=zeros(8); nd[0]=X[0]; nd[1]=partner(X[0],de); nd[2]=X[1]; nd[3]=partner(X[1],de); nd[4]=X[2]; nd[5]=partner(X[2],de); nd[6]=wa; nd[7]=wb
    F=zeros((11,8)); F[0,0]=ONE; F[1]=jet(ONE,0,7); F[3]=d1+(1/X[0]-1)*z1; F[4]=N7; F[5]=th7-nd[3]*N9; F[6]=N9; F[7]=th9-nd[5]*phi; F[8]=phi; F[9]=psifun(de,wa); F[10]=psifun(de,wb)
    O=(99,4,3,4,5,5,6,6,7,7,7)
    for j in range(8): F[2,j]=ONE/(j+1)
    S=zeros((8,11))
    for s in range(8):
        k=O[3+s]; L=[i for i in range(3+s) if O[i]>=k-1]; m=len(L); Q=zeros((m,m)); B=zeros((m,1))
        for j in range(m):
            for a in range(m): Q[j,a]=F[L[a],j]
            B[j,0]=F[3+s,j+1]-nd[s]*F[3+s,j]
        Y=solve(Q,B)
        for a in range(m): S[s,L[a]]=Y[a,0]
    I=(0,6,7,8,9,10); M=zeros((6,6)); Id=zeros((6,6)); V=zeros((6,6))
    for a in range(6):
        Id[a,a]=ONE; p=ONE
        for j in range(6): M[a,j]=F[I[a],j]*p; p=p*sc
    for j in range(6):
        p=ONE
        for k in range(4): V[k,j]=p; p=p*x[j]
        V[4,j]=t[0,j]; V[5,j]=t[1,j]
    return nd,S,(solve(M,Id),solve(V,Id))
@njit
def rowsat(u,e1,e5,a5,S,nd,h):
    """entries of the rows 0..10 at a stage with node u, where the rows e_1, e_5, A_5 have the entries e1, e5, a5.  The scale of a row: F as in prepare"""
    h[0]=e1; h[1]=e5; h[2]=a5
    for s in range(8):
        v=ONE*0
        for a in range(3+s): v=v+S[s,a]*h[a]
        h[3+s]=v/(u-nd[s])
@njit
def pick(h,v): v[0]=h[0]; v[1]=h[6]; v[2]=h[7]; v[3]=h[8]; v[4]=h[9]; v[5]=h[10]
@njit
def stages(nd,S):
    """W[s,j]: entry of row s (stage 6+s) at stage 6+j for j<s, diagonal g_s = 1 (then the functional is F/..: rows are scaled by the unknown entry z)."""
    W=zeros((8,8))
    for j in range(8):
        h=zeros(11); h[3+j]=ONE
        for s in range(j+1,8):
            v=ONE*0
            for a in range(3+s): v=v+S[s,a]*h[a]
            h[3+s]=v/(nd[j]-nd[s])
        for s in range(8): W[s,j]=h[3+s]
    return W
@njit
def solvez(W,h):
    """entries z_6..z_13 of the column 1: row_s . z = 0, sources h[3+s] (contribution of the stages <= 5)"""
    z=zeros(8)
    for s in range(8):
        v=h[3+s]
        for j in range(s): v=v+W[s,j]*z[j]
        z[s]=-v
    return z
@njit
def leftpart(b,x,y4,t,m):
    i=0 if m<2 else 1; j=0 if m==0 else 1; v=ONE*0
    for q in range(6): v=v+b[3+q]*(x[q]-y4)*t[i,q]*t[j,q]
    return v
@njit
def dstage(a,u,sc,x,t,out):
    """contribution of a stage with node u (data a of lino) to D_11, D_12, D_22"""
    y4=1-sc
    for m in range(3): out[m]=(sc-u*sc)*a[0 if m<2 else 1]*a[0 if m==0 else 1]/a[2]+leftpart(a,x,y4,t,m)
@njit
def setupX(X,sc,de,wa,wb,x,t):
    """everything that depends on X: (nd,S,G,W,Ds (8 x 3),E (2),K (2),C (3),K0 (3): D = C + b1 K0 + sum b_j P(u_j))"""
    nd,S,G=prepare(X,sc,de,wa,wb,x,t); W=stages(nd,S); Ds=zeros((8,3)); a=zeros(9); v=zeros(6); d=zeros(3); h=zeros(11); g=zeros(11)
    for j in range(8):
        for s in range(11): h[s]=ONE*0
        for s in range(j,8): h[3+s]=W[s,j]
        pick(h,v); lino(v,nd[j],G,sc,x,t,a); dstage(a,nd[j],sc,x,t,d); Ds[j]=d
    E=zeros(2); K=zeros(2); C=zeros(3); K0=zeros(3); y4=1-sc
    rowsat(0*ONE,ONE,0*ONE,0*ONE,S,nd,h); pick(h,v); lino(v,0*ONE,G,sc,x,t,a); E[0]=a[0]; E[1]=a[1]
    for m in range(3): C[m]=C[m]+leftpart(a,x,y4,t,m)
    rowsat(ONE,0*ONE,ONE,0*ONE,S,nd,g); pick(g,v); lino(v,ONE,G,sc,x,t,a)
    for m in range(3):
        C[m]=C[m]+leftpart(a,x,y4,t,m)
        for q in range(6):
            for k in range(4): C[m]=C[m]+G[1][q,k]/(k+1)*(x[q]-y4)*t[0 if m<2 else 1,q]*t[0 if m==0 else 1,q]
    for s in range(11): h[s]=h[s]+g[s]
    z=solvez(W,h); C=C+z@Ds if NB else C+z.dot(Ds)
    rowsat(0*ONE,0*ONE,0*ONE,ONE,S,nd,h); pick(h,v); lino(v,0*ONE,G,sc,x,t,a); K[0]=a[0]; K[1]=a[1]
    for m in range(3): K0[m]=leftpart(a,x,y4,t,m)
    z=solvez(W,h); K0=K0+z@Ds if NB else K0+z.dot(Ds)
    return nd,S,G,W,Ds,E,K,C,K0
@njit
def Pfun(u,pre,sc,x,t):
    nd,S,G,W,Ds,E,K,C,K0=pre; h=zeros(11); v=zeros(6); a=zeros(9); d=zeros(3); rowsat(u,0*ONE,0*ONE,ONE,S,nd,h); pick(h,v); lino(v,u,G,sc,x,t,a)
    dstage(a,u,sc,x,t,d); z=solvez(W,h); return d+z@Ds if NB else d+z.dot(Ds)
@njit
def weights(u,v): return (2*v-1)/(12*u*(v-u)*(1-u)),(1-2*u)/(12*v*(v-u)*(1-v)),(6*u*v-4*(u+v)+3)/(12*(1-u)*(1-v))
@njit
def five(X,u,v,sc,de,wa,wb,x,t):
    """T_1, T_2 at stage 1', D_11, D_12, D_22"""
    pre=setupX(X,sc,de,wa,wb,x,t); b2,b3,b4=weights(u,v); b1=1-b2-b3-b4; o=zeros(5)
    for i in range(2): o[i]=pre[5][i]+b1*pre[6][i]
    o[2:]=pre[7]+b1*pre[8]+b2*Pfun(u,pre,sc,x,t)+b3*Pfun(v,pre,sc,x,t)+b4*Pfun(ONE,pre,sc,x,t); return o
