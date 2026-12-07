"""Exact arithmetic modulo a prime P for lower triangular tableaux: rows with an order, adding a stage with a diagonal entry, tests from the definitions.
Conventions of NOTES.md. Parts of the arithmetic follow ../../nonlinear/build/game.py. DIRKP=prime in the environment changes the prime."""
import sys,os; sys.dont_write_bytecode=True
import numpy as np, random, numba
from math import comb
P=int(os.environ.get('DIRKP','2147483579')); DT=np.int64; assert 2**20<P<2**31
def njit(f): return numba.njit(cache=False)(f)
@njit
def _inv(a):
    r=1; e=P-2; a%=P
    while e:
        if e&1: r=r*a%P
        a=a*a%P; e>>=1
    return r
inv=lambda a:pow(int(a)%P,-1,P)                          # raises ValueError for 0
@njit
def _rref(M,ncol):
    n,m=M.shape; piv=[]; r=0
    for j in range(ncol):
        if r==n: break
        q=-1
        for i in range(r,n):
            if M[i,j]!=0: q=i; break
        if q<0: continue
        if q!=r:
            for k in range(m): t=M[q,k]; M[q,k]=M[r,k]; M[r,k]=t
        iv=_inv(M[r,j])
        for k in range(j,m): M[r,k]=M[r,k]*iv%P
        for i in range(n):
            f=M[i,j]
            if i!=r and f!=0:
                for k in range(j,m): M[i,k]=(M[i,k]-f*M[r,k])%P
        piv.append(j); r+=1
    return np.array(piv+[0])[:r]
def rref(M,ncol=None):
    """reduced copy and pivots"""
    M=np.ascontiguousarray(M%P).copy()
    if not M.size: return M,[]
    p=_rref(M,M.shape[1] if ncol is None else ncol); return M,p.tolist()
def rank(M): return len(rref(M)[1])
def null(M):
    """basis (rows) of {v: M v = 0}"""
    n=M.shape[1]; R,piv=rref(M); s=set(piv); free=[j for j in range(n) if j not in s]; N=np.zeros((len(free),n),dtype=DT)
    for a,j in enumerate(free):
        N[a,j]=1
        for i,pj in enumerate(piv): N[a,pj]=(-R[i,j])%P
    return N
@njit
def _mul(A,B):
    n,m=A.shape; l=B.shape[1]; C=np.zeros((n,l),dtype=np.int64)
    for i in range(n):
        for k in range(m):
            a=A[i,k]
            if a!=0:
                for j in range(l): C[i,j]=(C[i,j]+a*B[k,j])%P
    return C
def mul(A,B): return _mul(np.ascontiguousarray(A%P),np.ascontiguousarray(B%P))
def solve_left(G,T):
    """y with y G = T (T a vector), or None"""
    n=len(G)
    if n==0: return None if (T%P).any() else np.zeros(0,dtype=DT)
    M,piv=rref(np.concatenate([G.T,np.asarray(T,dtype=DT).reshape(-1,1)],1)); 
    if n in piv: return None
    y=np.zeros(n,dtype=DT)
    for i,j in enumerate(piv): y[j]=M[i,n]
    return y
IV=np.array([0]+[pow(d,-1,P) for d in range(1,600)],dtype=DT)
# polynomials: rows of coefficients, constant term first. A space U of P_j is a matrix with j+1 columns.
def pad(U,m): R=np.zeros((len(U),m),dtype=DT); k=min(m,U.shape[1]); R[:,:k]=U[:,:k]; assert not U[:,k:].any(); return R
def Jop(U): R=np.zeros((len(U),U.shape[1]+1),dtype=DT); R[:,1:]=U*IV[1:U.shape[1]+1]%P; return R
def top(U): R=np.zeros((len(U),U.shape[1]+1),dtype=DT); R[:,1:]=U; return R
def Sx(U,x,kappa):
    """(J-kappa)U + (t-x)U, generators"""
    V=pad(U,U.shape[1]+1); return np.concatenate([(Jop(U)-kappa*V)%P,(top(U)-x*V)%P])
def cut(U,f):
    """subspace of U killed by the functional f"""
    if not len(U): return U
    return mul(null(mul(U,f.reshape(-1,1)).T),U)
def powers(x,n): return np.array([pow(int(x)%P,d,P) for d in range(n)],dtype=DT)
def rvec(rnd,n): return np.array([rnd.randrange(1,P) for _ in range(n)],dtype=DT)
def det(M):
    M=np.array(M%P); n=len(M); return int(_det(np.ascontiguousarray(M)))
@njit
def _det(M):
    n=len(M); d=1
    for j in range(n):
        q=-1
        for i in range(j,n):
            if M[i,j]!=0: q=i; break
        if q<0: return 0
        if q!=j:
            for k in range(n): t=M[q,k]; M[q,k]=M[j,k]; M[j,k]=t
            d=P-d
        d=d*M[j,j]%P; iv=_inv(M[j,j])
        for i in range(j+1,n):
            f=M[i,j]*iv%P
            if f:
                for k in range(j,n): M[i,k]=(M[i,k]-f*M[j,k])%P
    return d
def interpolate(xs,ys):
    n=len(xs); V=np.array([[pow(int(x),d,P) for d in range(n)]+[int(y)] for x,y in zip(xs,ys)],dtype=DT); R,piv=rref(V,n); assert len(piv)==n; return [int(R[i,n]) for i in range(n)]
def simple_roots(f,rnd):
    """all simple roots in F_P of a polynomial (constant term first)"""
    def trim(a):
        while a and a[-1]%P==0: a.pop()
        return a
    def dm(a,b):
        a=a[:]; iv=inv(b[-1]); q=[0]*max(len(a)-len(b)+1,0)
        while len(a)>=len(b):
            c=a[-1]*iv%P; d=len(a)-len(b); q[d]=c
            for i,x in enumerate(b): a[d+i]=(a[d+i]-c*x)%P
            a.pop()
        return q,trim(a)
    def mp(a,b,m):
        r=[0]*(len(a)+len(b)-1) if a and b else []
        for i,x in enumerate(a):
            for j,y in enumerate(b): r[i+j]=(r[i+j]+x*y)%P
        return dm(trim(r),m)[1]
    def pw(a,e,m):
        r=[1]
        while e:
            if e&1: r=mp(r,a,m)
            a=mp(a,a,m); e>>=1
        return r
    def gcd(a,b):
        while b: a,b=b,dm(a,b)[1]
        return a
    f0=trim([int(x)%P for x in f])
    if len(f0)<2: return []
    if len(f0)==2: return [-f0[0]*inv(f0[1])%P]
    x=pw([0,1],P,f0); x=x+[0]*(2-len(x)); x[1]=(x[1]-1)%P; g=gcd(f0,trim(x)); out=[]
    def split(g):
        if len(g)<2: return
        if len(g)==2: out.append(-g[0]*inv(g[1])%P); return
        while True:
            h=pw([rnd.randrange(P),1],(P-1)//2,g); h=h+[0]*(1-len(h)); h[0]=(h[0]-1)%P; d=gcd(g,trim(h))
            if 1<len(d)<len(g): split(d); split(dm(g,d)[0]); return
    split(g); df=[i*a%P for i,a in enumerate(f0)][1:]
    return [r for r in out if sum(a*pow(r,i,P) for i,a in enumerate(df))%P]
class Fail(Exception): pass
INF=10**6
class Sys:
    """Ordinary tableau (z = 1, c = A1) built stage by stage. rows: (order, functional on t^0..t^order, row, least valuation on its support)"""
    def __init__(s,cap,seed=1,linear=True):
        s.cap=cap; s.rnd=random.Random(seed); s.A=np.zeros((cap,cap),dtype=DT); s.c=[]; s.val=[]; s.n=0; s.rows=[]; s.linear=linear; s.vmin=0
    def first(s,kappa):
        """first stage: node kappa = a_11. kappa = 0: all orders, functional f(0). Otherwise order 1, functional f(kappa)"""
        assert s.n==0; s.A[0,0]=kappa; s.c.append(int(kappa)%P); e=np.zeros(s.cap,dtype=DT); e[0]=1; s.n=1
        if kappa: s.rows.append((1,np.array([1,kappa],dtype=DT),e,2)); s.val.append(2)
        else: s.rows.append((INF,np.array([1],dtype=DT),e,INF)); s.val.append(INF)
    def table(s,j,vmin=0):
        G=[];R=[]
        for o,f,r,v in s.rows:
            if o>=j and v>=vmin: g=np.zeros(j+1,dtype=DT); m=min(len(f),j+1); g[:m]=f[:m]; G.append(g); R.append(r)
        return (np.array(G),np.array(R)) if G else (np.zeros((0,j+1),dtype=DT),np.zeros((0,s.cap),dtype=DT))
    def space(s,j,vmin=None): return null(s.table(j,s.vmin if vmin is None else vmin)[0])
    def row(s,j,mu,vmin=0):
        G,R=s.table(j,vmin); y=solve_left(G,mu)
        if y is None: raise Fail("functional not available, order %d"%j)
        return mul(y[None,:],R)[0] if len(y) else np.zeros(s.cap,dtype=DT)
    def stage(s,x,kappa,o,nu,mp=None):
        """Lemma 2: node x, diagonal entry kappa, order o >= 1, functional nu on P_o. mp: the row m' if it is prescribed"""
        x%=P; kappa%=P; nu=np.asarray(nu,dtype=DT)[:o+1]%P; assert len(nu)==o+1
        g=s.row(o-1,(nu[1:]*IV[1:o+1]-kappa*nu[:o])%P)
        if mp is None: mp=s.row(o-1,(x*nu[:o]-nu[1:])%P,s.vmin)
        m=np.zeros(s.cap,dtype=DT); v=o+1
        for u in np.nonzero(mp)[0]:
            if (s.c[u]-x)%P==0: raise Fail("node used")
            m[u]=int(mp[u])*inv(s.c[u]-x)%P; v=min(v,s.val[u])
        z=(int(nu[0])+sum(map(int,m)))%P
        if z==0: raise Fail("z=0")
        n=s.n; s.A[n]=(g+mul(m[None,:],s.A)[0]-kappa*m)%P*inv(z)%P; assert not s.A[n,n:].any(); s.A[n,n]=kappa; assert (sum(map(int,s.A[n]))-x)%P==0
        assert s.linear or 2*v>=o+1
        r=(-m)%P; r[n]=z; s.c.append(int(x)); s.val.append(v); s.rows.append((o,nu.copy(),r,v)); s.n+=1; return r
    def snap(s): return s.n,len(s.rows)
    def restore(s,t):
        n,r=t; s.A[n:]=0; del s.c[n:]; del s.val[n:]; del s.rows[r:]; s.n=n
    def matrix(s): return s.A[:s.n,:s.n].copy()
    def coefficient_rows(s,K): return np.array([s.row(K,np.eye(K+1,dtype=DT)[d]) for d in range(K+1)])[:,:s.n]
# ---------- tests from the definitions: only A (and b) are used; c = A1 ---------------------------
def rsum(A): return np.array([sum(map(int,r))%P for r in A],dtype=DT)
def stacked(A,k):
    """basis of the stacked columns (w(A,C)1 | coefficients of w(J,t)1), |w| <= j, for j = 0..k: list of (matrix in reduced form, pivots)"""
    n=len(A); assert not np.triu(A,1).any(); c=rsum(A); w=k+1; new=np.zeros((1,n+w),dtype=DT); new[0,:n]=1; new[0,n]=1; R,piv=rref(new); new=R; out=[(R,piv)]
    AT=np.ascontiguousarray(A.T)
    for j in range(1,k+1):
        x,q=new[:,:n],new[:,n:]; Jq=np.zeros_like(q); Jq[:,1:]=q[:,:-1]*IV[1:w]%P; tq=np.zeros_like(q); tq[:,1:]=q[:,:-1]
        V=np.concatenate([np.concatenate([mul(x,AT),Jq],1),np.concatenate([x*c%P,tq],1)])
        V=(V-mul(V[:,piv],R))%P; V,p2=rref(V); V=V[:len(p2)]
        if len(p2): R=(R-mul(R[:,p2],V))%P; R=np.concatenate([R,V]); piv=piv+p2
        new=V; out.append((R,piv))
    return out
def profile(A,k):
    """[(dim E_j, admissible at j)], j = 0..k"""
    n=len(A); return [(sum(p<n for p in piv),all(p<n for p in piv)) for R,piv in stacked(A,k)]
def linear_order(A,b,k):
    """largest p <= k+1 such that all caterpillar conditions with |w| <= p-1 hold"""
    n=len(A); h=IV[1:k+2]; p=0
    for R,_ in stacked(A,k):
        if ((mul(R[:,:n],b[:,None])-mul(R[:,n:],h[:,None]))%P).any(): return p
        p+=1
    return p
def coefficient_rows(A,e):
    """B with B x = coefficients of the polynomial of x, x in E_e"""
    n=len(A); R,piv=stacked(A,e)[-1]; assert all(p<n for p in piv),"not admissible"; M,p=rref(R); B=np.zeros((e+1,n),dtype=DT)
    for i,j in enumerate(p): B[:,j]=M[i,n:]
    assert not ((mul(B,M[:,:n].T)-M[:,n:].T)%P).any(); return B
def compress(A,e):
    """earliest independent rows of the columns of E_e (cgpt/asymptotic-stage-growth.md); keeps diagonal entries"""
    n=len(A); X=stacked(A,e)[-1][0][:,:n].T.copy(); _,rows=rref(X.T); M,p=rref(np.concatenate([X[rows].T,X.T],1),len(rows)); assert len(p)==len(rows); L=M[:len(rows),len(rows):].T
    B=mul(A[rows],L); assert not np.triu(B,1).any(); return B,rows
# ---------- rooted trees and power series ----------------------------------------------------------
from functools import lru_cache
@lru_cache(None)
def trees(n):
    def forests(m,mx):
        if m==0: yield (); return
        for k in range(min(m,mx[0]),0,-1):
            for i,t in enumerate(trees(k)):
                if (k,i)<=mx:
                    for f in forests(m-k,(k,i)): yield ((k,i),)+f
    return tuple(forests(n-1,(n-1,10**9)))
def tree_failures(A,b,N):
    """number of violated order conditions for n = 1..N (all rooted trees with n vertices)"""
    U={};g={};out=[]
    for n in range(1,N+1):
        T=trees(n); X=np.ones((len(A),len(T)),dtype=DT); ga=np.full(len(T),n,dtype=DT)
        for i,t in enumerate(T):
            for k,a in t: X[:,i]=X[:,i]*U[k][:,a]%P; ga[i]=ga[i]*g[k][a]%P
        g[n]=ga; out.append(int(((mul(b[None,:],X)[0]*ga-1)%P!=0).sum()))
        if n<N: U[n]=mul(A,X)
    return out
@njit
def _smul(a,b,n):
    c=np.zeros(n,dtype=np.int64)
    for i in range(n):
        if a[i]:
            for j in range(n-i): c[i+j]=(c[i+j]+a[i]*b[j])%P
    return c
@njit
def _sinv(a,n):
    c=np.zeros(n,dtype=np.int64); i0=_inv(a[0]); c[0]=i0
    for k in range(1,n):
        s=0
        for j in range(1,k+1): s=(s+a[j]*c[k-j])%P
        c[k]=(P-s)*i0%P
    return c
@njit
def _F(y,C,n):
    """right-hand side in dimension 2: all monomials of degree <= 3, 1/(1+y1+2y2), 1/((1+y1+2y2)(1+y2))"""
    m=np.zeros((12,n),dtype=np.int64); m[0,0]=1; m[1]=y[0]; m[2]=y[1]; m[3]=_smul(y[0],y[0],n); m[4]=_smul(y[0],y[1],n); m[5]=_smul(y[1],y[1],n)
    m[6]=_smul(m[3],y[0],n); m[7]=_smul(m[3],y[1],n); m[8]=_smul(m[5],y[0],n); m[9]=_smul(m[5],y[1],n)
    u=(y[0]+2*y[1])%P; u[0]=(u[0]+1)%P; v=y[1].copy(); v[0]=(v[0]+1)%P; m[10]=_sinv(u,n); m[11]=_smul(m[10],_sinv(v,n),n)
    out=np.zeros((2,n),dtype=np.int64)
    for i in range(2):
        for r in range(12):
            for d in range(n): out[i,d]=(out[i,d]+C[i,r]*m[r,d])%P
    return out
@njit
def _exact(y0,C,n):
    y=np.zeros((2,n),dtype=np.int64); y[:,0]=y0
    for d in range(1,n):
        k=_F(y[:,:d].copy(),C,d); y[:,d]=k[:,d-1]*_inv(d)%P
    return y
@njit
def _rk(A,b,y0,C,n):
    s=len(A); K=np.zeros((s,2,n),dtype=np.int64)
    for i in range(s):
        Y=np.zeros((2,n),dtype=np.int64); Y[:,0]=y0
        for j in range(i):
            if A[i,j]: Y=(Y+A[i,j]*K[j])%P
        if A[i,i]==0: K[i,:,1:]=_F(Y,C,n)[:,:n-1]
        else:                                              # implicit stage: one more power of h in each sweep
            for d in range(1,n):
                k=_F(Y[:,:d].copy(),C,d); K[i,:,d]=k[:,d-1]
                for r in range(2): Y[r,d]=(Y[r,d]+A[i,i]*K[i,r,d])%P
    Y=np.zeros((2,n),dtype=np.int64); Y[:,0]=y0
    for j in range(s): Y=(Y+b[j]*K[j])%P
    return Y
def series_order(A,b,p,seed=1):
    """largest q <= p+2 such that the numerical solution of a random nonlinear system agrees with the exact one modulo h^{q+1}"""
    r=np.random.default_rng(seed); C=r.integers(1,P,(2,12)); y0=r.integers(1,P,2); n=p+3; assert not np.triu(A,1).any()
    E=(_rk(np.ascontiguousarray(A),b,y0,C,n)-_exact(y0,C,n))%P; bad=[d for d in range(n) if E[:,d].any()]; return bad[0]-1 if bad else n-1
