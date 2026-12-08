# Right half I alpha with right end F2 (NOTES.md, Section 3).  Executed in the name space of rh.py (double precision, numba) or rhmp.py (mpmath) of ../order14_nonlinear2.
# Unit: node of stages 4', 5' = 1.  a, b: parameters of v0; nodes of 10', 11': g.  Polynomials: coefficients s^0..s^7 in arrays of length 8.
@njit
def pJ(f):
    r=zeros(8)
    for i in range(7): r[i+1]=f[i]/(i+1)
    return r
@njit
def pS(f):
    r=zeros(8)
    for i in range(7): r[i+1]=f[i]
    return r
@njit
def lsq8(M,B):
    """least squares by normal equations with scaled columns (consistent systems)"""
    n,m=M.shape; N=zeros((m,m)); r=zeros((m,1)); sc=zeros(m)
    for i in range(m):
        s=ONE*0
        for k in range(n): s=s+abs(M[k,i])
        sc[i]=1/s
    for i in range(m):
        for j in range(m):
            for k in range(n): N[i,j]=N[i,j]+M[k,i]*M[k,j]*sc[i]*sc[j]
        for k in range(n): r[i,0]=r[i,0]+M[k,i]*B[k]*sc[i]
    x=solve(N,r); y=zeros(m)
    for i in range(m): y[i]=x[i,0]*sc[i]
    return y
@njit
def constF2(a,b,c,w,wb):
    """D, z, g, functionals nu_10, nu_11, nu_w, nu_w' (moments 0..7), misfit of the equation for g"""
    v=zeros(8); v[1]=ONE; v[2]=-b; v[3]=2*a/3+b; v[4]=-5*a/6-b/3; v[5]=3*a/10; d1=ONE*0; d2=ONE*0
    for j in range(6): d1=d1+j*v[j]; d2=d2+j*(j-1)*v[j]
    D=-d1; z=-d2-D*2*v[2]; h=zeros(8); h[3]=ONE/3; h[4]=-ONE/2; h[5]=ONE/5; om=pJ(v); sv=pS(v); sh=pS(h); M=zeros((6,4)); r=zeros(6)
    for k in range(6): M[k,0]=h[k+1]; M[k,1]=v[k+1]; M[k,2]=sv[k+1]; M[k,3]=om[k+1]; r[k]=sh[k+1]
    q=lsq8(M,r); g=q[0]; mis=ONE*0
    for k in range(6):
        e=-r[k]
        for j in range(4): e=e+M[k,j]*q[j]
        mis=mis+abs(e)
    N9=jet(ONE,2,7)+D*jet(0*ONE,2,7)+z*jet(0*ONE,1,7); jh=pJ(h); ssv=pS(sv); Jo=pJ(om); so=pS(om)
    Q=zeros((6,6)); B=zeros((6,1)); B[5,0]=ONE                                              # nu_10: kills JV, (s-g)V; fixed modulo nu_9
    for k in range(6): Q[0,k]=om[k+1]; Q[1,k]=jh[k+1]; Q[2,k]=sv[k+1]-g*v[k+1]; Q[3,k]=sh[k+1]-g*h[k+1]; Q[4,k]=N9[k+1]/(k+1)**2; Q[5,k]=ONE*(1+k%2)/(k+1)
    X=solve(Q,B); n10=zeros(8)
    for k in range(6): n10[k+1]=X[k,0]
    P=zeros((7,7)); B7=zeros((7,1)); B7[6,0]=ONE; L=(v,sv,ssv,om,so,Jo)                     # nu_11 kills v0 P_2, om P_1, J om
    for i in range(6):
        for k in range(7): P[i,k]=L[i][k+1]
    for k in range(7): P[6,k]=ONE*(1+k%3)/(k+1)
    X=solve(P,B7); n11=zeros(8)
    for k in range(7): n11[k+1]=X[k,0]
    KK=(0,1,-27,225,-825,1485,-1287,429); K=zeros(8); p=ONE
    for j in range(8): K[j]=KK[j]*p; p=p*c
    nw=zeros((2,8)); W=(w,wb); L2=(om,Jo,so,K,v,sv)
    for e in range(2):
        for i in range(6):
            for k in range(7): P[i,k]=L2[i][k+1]
        for k in range(7): P[6,k]=n11[k+1]/(k+1)**4
        B7=zeros((7,1)); B7[4,0]=ONE; B7[5,0]=W[e]; X=solve(P,B7)
        for k in range(7): nw[e,k+1]=X[k,0]
    return D,z,g,n10,n11,nw,mis
@njit
def rhalfF2(h,sc,w,wb,cst):
    """h = (r2,r3,x6,x9) in units of sc.  Output as rhalf (without the mixings)"""
    D,z,g,n10,n11,nw,mis=cst; al,be=h[0],h[1]; A=zeros((13,13)); c=zeros(13); R=zeros((11,13)); F=zeros((11,8)); O=[99,4,3,0,0,0,0,0,0,0,0]
    gg=6*al*be-4*(al+be)+3; a32=be*(be-al)/(2*al*(1-2*al)); a42=(1-al)*(al+be-1-(2*be-1)*(2*be-1))/(2*al*(be-al)*gg); a43=(1-2*al)*(1-al)*(1-be)/(be*(be-al)*gg)
    b2=(2*be-1)/(12*al*(be-al)*(1-al)); b3=(1-2*al)/(12*be*(be-al)*(1-be)); b4=gg/(12*(1-al)*(1-be))
    c[1]=al; c[2]=be; c[3]=ONE; c[4]=ONE; A[1,0]=al; A[2,0]=be-a32; A[2,1]=a32; A[3,0]=1-a42-a43; A[3,1]=a42; A[3,2]=a43; A[4,0]=1-b2-b3-b4; A[4,1]=b2; A[4,2]=b3; A[4,3]=b4
    R[0,0]=ONE; F[0,0]=ONE; R[1,4]=ONE; F[1]=jet(ONE,0,7); R[2]=A[4]
    for j in range(8): F[2,j]=ONE/(j+1)
    nr=3; d1=jet(ONE,1,7); z1=jet(0*ONE,1,7); z2=jet(0*ONE,2,7); e2=jet(ONE,2,7); x6=h[2]; x7=partner(x6,D); x9=h[3]; x8=partner(x9,D)
    nr=add(A,c,R,F,O,nr,5,4,x6,d1+(1/x6-1)*z1); nr=add(A,c,R,F,O,nr,6,5,x7,d1+D*z1); nr=add(A,c,R,F,O,nr,7,5,x8,(1-x9)*e2-x9*(D*z2+z*z1)); nr=add(A,c,R,F,O,nr,8,6,x9,e2+D*z2+z*z1)
    nr=add(A,c,R,F,O,nr,9,6,g,n10.copy()); nr=add(A,c,R,F,O,nr,10,7,g,n11.copy()); nr=add(A,c,R,F,O,nr,11,7,w,nw[0].copy()); nr=add(A,c,R,F,O,nr,12,7,wb,nw[1].copy())
    A=A*sc; c=c*sc; p=ONE
    for j in range(8):
        for i in range(11): F[i,j]=F[i,j]*p
        p=p*sc
    for i in range(13): R[2,i]=R[2,i]*sc
    for i in range(8): F[2,i]=F[2,i]*sc
    return A,c,R,F,O
@njit
def mix(v,p,th):
    """stage p+1 (0-based index p, partner p-1) replaced by (1-th) itself + th the previous one"""
    w=v.copy(); w[p]=v[p]/(1-th); w[p-1]=v[p-1]-th*w[p]; return w
@njit
def quad(y4,x,t,c,rho,eta,T,skip,wt):
    """sum over all stages but the reflected pair skip of b (c-y4 or 1) t_i t_j, and for the pair the part without X and the vector delta"""
    n=zeros(6); b1=zeros(6); o=zeros(3); I=(0,0,1); J=(0,1,1)
    for i in range(13):
        for j in range(6): b1[j]=b1[j]+rho[i,j]
    for m in range(3):
        for j in range(6): o[m]=o[m]+b1[j]*((x[j]-y4) if wt else 1)*t[I[m],j]*t[J[m],j]
        for i in range(13):
            if i!=skip and i!=skip-1 and not (wt and (i==3 or i==4)): o[m]=o[m]+((1-c[i]-y4) if wt else 1)*T[I[m],i]*T[J[m],i]/eta[i]
    p=skip; r=(T[0,p]/eta[p],T[1,p]/eta[p]); d=(T[0,p-1]-r[0]*eta[p-1],T[1,p-1]-r[1]*eta[p-1]); f=(1-c[p]-y4) if wt else ONE
    for m in range(3): o[m]=o[m]+f*(r[I[m]]*d[J[m]]+r[J[m]]*d[I[m]]+r[I[m]]*r[J[m]]*(eta[p]+eta[p-1]))
    return o,d[0],d[1],f
