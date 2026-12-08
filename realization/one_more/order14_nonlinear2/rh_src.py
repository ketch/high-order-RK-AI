# Source for both modes (numba double precision: rh.py; mpmath: rhmp.py).  Uses njit, zeros, solve, Fraction-free arithmetic.
# Right half of type I alpha F4 (13 stages, reflected, entries 1), join with the left part, residuals of the conditions b t_i in hat-F_6.
@njit
def jet(a,k,n):
    """f^(k)(a) on s^0..s^n"""
    r=zeros(n+1)
    for j in range(k,n+1):
        v=ONE
        for i in range(k): v=v*(j-i)
        for i in range(j-k): v=v*a
        r[j]=v
    return r
@njit
def add(A,c,R,F,O,nr,n,k,x,nu):
    """new stage n (0-based) of order k, node x, functional nu (nu[0] ignored); R,F,O: rows, functionals, orders"""
    I=[i for i in range(nr) if O[i]>=k-1]; m=len(I); M=zeros((m,m)); B=zeros((m,2)); nu[0]=ONE*0
    for j in range(m):
        for a in range(m): M[j,a]=F[I[a],j]
        B[j,0]=nu[j+1]-x*nu[j]; B[j,1]=nu[j+1]/(j+1)
    X=solve(M,B); tau=zeros(n); g=zeros(n)
    for i in range(n):
        si=ONE*0
        for a in range(m): si=si+X[a,0]*R[I[a],i]; g[i]=g[i]+X[a,1]*R[I[a],i]
        tau[i]=si/(x-c[i]) if abs(x-c[i])>TINY else ONE*0
    ze=ONE*0
    for i in range(n): ze=ze+tau[i]
    for i in range(n):
        v=g[i]
        for l in range(i+1,n): v=v+tau[l]*A[l,i]
        A[n,i]=v/ze; R[nr,i]=-tau[i]
    R[nr,n]=ze; c[n]=x; O[nr]=k
    for j in range(8): F[nr,j]=nu[j]
    return nr+1
@njit
def partner(x,de): return (1-x)/((1-x)-de*x)
@njit
def psifun(de,w):
    b=(de+1)*w-1; k=1-w; n2=(b*(24*de*de*w+12*de*w+12*de-12*w+12)-k*(84*de*de*w+24*de*de+96*de*w+12*de+12*w-12))/w; n=12*de*(de+1)
    return 2*b*jet(ONE,3,7)+(b+k)*jet(ONE,4,7)+2*b*de*jet(0*ONE,3,7)+k*de*jet(0*ONE,4,7)+k*n*jet(0*ONE,2,7)+n2*jet(0*ONE,1,7)
@njit
def rhalf(h,sc,de,wa,wb):
    """h = (r2,r3,x6,x8,x10) in units of sc.  Returns A (13 x 13), c, R, F (rows: 0 = e_1, 1 = e_5, 2 = A_5, then stages 6..13), O"""
    al,be=h[0],h[1]; A=zeros((13,13)); c=zeros(13); R=zeros((11,13)); F=zeros((11,8)); O=[99,4,3,0,0,0,0,0,0,0,0]
    g=6*al*be-4*(al+be)+3; a32=be*(be-al)/(2*al*(1-2*al)); a42=(1-al)*(al+be-1-(2*be-1)*(2*be-1))/(2*al*(be-al)*g); a43=(1-2*al)*(1-al)*(1-be)/(be*(be-al)*g)
    b2=(2*be-1)/(12*al*(be-al)*(1-al)); b3=(1-2*al)/(12*be*(be-al)*(1-be)); b4=g/(12*(1-al)*(1-be))
    c[1]=al; c[2]=be; c[3]=ONE; c[4]=ONE; A[1,0]=al; A[2,0]=be-a32; A[2,1]=a32; A[3,0]=1-a42-a43; A[3,1]=a42; A[3,2]=a43; A[4,0]=1-b2-b3-b4; A[4,1]=b2; A[4,2]=b3; A[4,3]=b4
    R[0,0]=ONE; F[0,0]=ONE; R[1,4]=ONE; F[1]=jet(ONE,0,7); R[2]=A[4]
    for j in range(8): F[2,j]=ONE/(j+1)
    nr=3; d1=jet(ONE,1,7); z1=jet(0*ONE,1,7); x6=h[2]; x7=partner(x6,de); x8=h[3]; x9=partner(x8,de); x10=h[4]; x11=partner(x10,de)
    nr=add(A,c,R,F,O,nr,5,4,x6,d1+(1/x6-1)*z1); N7=d1+de*z1; nr=add(A,c,R,F,O,nr,6,5,x7,N7.copy())
    N9=jet(ONE,2,7)+de*jet(0*ONE,2,7); th7=zeros(8); th9=zeros(8)
    for j in range(8): th7[j]=j*N7[j]; th9[j]=j*N9[j]
    phi=jet(ONE,3,7)+de*jet(0*ONE,3,7)+12*de*(de+1)*z1
    nr=add(A,c,R,F,O,nr,7,5,x8,th7-x9*N9); nr=add(A,c,R,F,O,nr,8,6,x9,N9.copy()); nr=add(A,c,R,F,O,nr,9,6,x10,th9-x11*phi); nr=add(A,c,R,F,O,nr,10,7,x11,phi)
    nr=add(A,c,R,F,O,nr,11,7,wa,psifun(de,wa)); nr=add(A,c,R,F,O,nr,12,7,wb,psifun(de,wb))
    A=A*sc; c=c*sc; p=ONE
    for j in range(8):
        for i in range(11): F[i,j]=F[i,j]*p
        p=p*sc
    for i in range(13): R[2,i]=R[2,i]*sc
    for i in range(8): F[2,i]=F[2,i]*sc
    return A,c,R,F,O
@njit
def leftdata(nu,w3,w0,wp,w1,w2):
    """nodes of W_L = stages 1,8,..,12 and the columns t_1, t_2 there; nu: moments of nu_12"""
    x=zeros(6); x[1]=w0; x[2]=wp; x[3]=w1; x[4]=w2; x[5]=w3; t=zeros((2,6)); t[0,1]=ONE; t[1,2]=ONE
    # nu((t-w3) .) = sum s_j delta_{x_j} on P_6, j=0..4
    M=zeros((5,5)); B=zeros((5,2)); p=zeros(5); 
    for j in range(5): p[j]=ONE
    for k in range(5):
        for j in range(5): M[k,j]=p[j]; p[j]=p[j]*x[j]
        B[k,0]=nu[k+1]-w3*nu[k]; B[k,1]=nu[k+1]/(k+1)
    S=solve(M,B)
    # L1 without w2, L2 without w1: combinations of the two
    for (a,b,q) in ((3,4,3),(4,3,4)):
        l=zeros(5)
        for j in range(5): l[j]=S[b,1]*S[j,0]-S[b,0]*S[j,1]
        t[0,q]=-l[1]/l[a]; t[1,q]=-l[2]/l[a]
    ze=nu[0]
    for j in range(5): ze=ze-S[j,0]/(x[j]-w3)
    for i in range(2):
        v=ONE*0
        for j in range(5): v=v+S[j,0]/(x[j]-w3)*t[i,j]
        t[i,5]=-v/ze
    return x,t
@njit
def joindata(c,R,F,x,t):
    """rho (13 x 6), eta, T (2 x 13), f (6 x 13)"""
    I=(0,6,7,8,9,10); M=zeros((6,6)); B=zeros((6,13))
    for a in range(6):
        for j in range(6): M[a,j]=F[I[a],j]
        sm=ONE*0
        for i in range(13): B[a,i]=R[I[a],i]; sm=sm+R[I[a],i]
        M[a,0]=sm
    f=solve(M,B); V=zeros((6,6)); rhs=zeros((6,13))
    for j in range(6):
        p=ONE
        for k in range(4): V[k,j]=p; p=p*x[j]
        V[4,j]=t[0,j]; V[5,j]=t[1,j]
    for i in range(13):
        for k in range(4):
            v=ONE*0
            for j in range(6): v=v+f[j,i]*(c[i]*BE[j,k]-BE[j+1,k])
            rhs[k,i]=v
    g=solve(V,rhs); rho=zeros((13,6)); eta=zeros(13); T=zeros((2,13))
    for i in range(13):
        e=ONE*0
        for j in range(6): e=e+f[j,i]/(j+1)
        for j in range(6):
            rho[i,j]=g[j,i]/(x[j]-1+c[i]); e=e-rho[i,j]; T[0,i]=T[0,i]-rho[i,j]*t[0,j]; T[1,i]=T[1,i]-rho[i,j]*t[1,j]
        eta[i]=e
    return rho,eta,T,f
@njit
def mixcol(v,th):
    """stage 5 replaced by (1-th) stage 5 + th stage 4: coordinates of rows of the full method (columns of the half) change as below"""
    w=v.copy(); w[4]=v[4]/(1-th); w[3]=v[3]-th*w[4]; return w
@njit
def residual(p,sc,de,wa,wb,x,t,out):
    """p = (r2,r3,x6,x8,x10,th); out: 12 residuals r_a . (T_i/eta), a = 1',9'..13' """
    A,c,R,F,O=rhalf(p[:5],sc,de,wa,wb); rho,eta,T,f=joindata(c,R,F,x,t); e=mixcol(eta,p[5]); I=(0,6,7,8,9,10); m=0
    for i in range(2):
        q=mixcol(T[i],p[5])
        for a in I:
            v=ONE*0; s=ONE*0; r=mixcol(R[a],p[5])
            for j in range(13): u=r[j]*q[j]/e[j]; v=v+u; s=s+abs(u)
            out[m]=v; out[12+m]=s; m+=1
    return c,eta,T
