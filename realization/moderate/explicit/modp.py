"""Exact linear algebra modulo a prime, spans of forests, and the nonlinear joining as a linear system.
NLP=prime chooses the modulus (default 2147483579)."""
import os,sys
sys.dont_write_bytecode=True
os.environ.setdefault('NUMBA_CACHE_DIR',os.path.join(os.path.dirname(os.path.abspath(__file__)),'tmp','numba'))
import numpy as np, numba, random
P=int(os.environ.get('NLP','2147483579'))
nj=numba.njit(cache='NLP' not in os.environ)
@nj
def _inv(a):
    r=1; e=P-2; a%=P
    while e:
        if e&1: r=r*a%P
        a=a*a%P; e>>=1
    return r
@nj
def mul(A,B):
    n,k=A.shape; m=B.shape[1]; C=np.zeros((n,m),np.int64)
    for i in range(n):
        for l in range(k):
            a=A[i,l]
            if a:
                for j in range(m): C[i,j]=(C[i,j]+a*B[l,j])%P
    return C
@nj
def _rref(M,nc):
    r=0; n,m=M.shape; piv=[-1]
    for j in range(nc):
        if r==n: break
        k=-1
        for i in range(r,n):
            if M[i,j]: k=i; break
        if k<0: continue
        if k!=r:
            for l in range(m): t=M[k,l]; M[k,l]=M[r,l]; M[r,l]=t
        v=_inv(M[r,j])
        for l in range(j,m): M[r,l]=M[r,l]*v%P
        for i in range(n):
            if i!=r and M[i,j]:
                a=M[i,j]
                for l in range(j,m):
                    if M[r,l]: M[i,l]=(M[i,l]-a*M[r,l])%P
        piv.append(j); r+=1
    return np.array(piv[1:],np.int64)
def rref(M,nc=None):
    """reduced copy (nonzero rows only) and pivots"""
    M=np.ascontiguousarray(np.array(M,dtype=np.int64)%P); pv=_rref(M,M.shape[1] if nc is None else nc); return (M[:len(pv)] if nc is None else M),pv
def null(M):
    """rows: basis of {x: M x = 0}"""
    M=np.asarray(M,dtype=np.int64); n=M.shape[1]
    if len(M)==0: return np.eye(n,dtype=np.int64)
    R,pv=rref(M); free=[j for j in range(n) if j not in set(pv.tolist())]; N=np.zeros((len(free),n),np.int64)
    for a,j in enumerate(free):
        N[a,j]=1
        for i,q in enumerate(pv): N[a,q]=(-R[i,j])%P
    return N
def solve(M,b):
    """one solution x of M x = b (columns) and the null space, or (None,None)"""
    n=M.shape[1]; b=np.asarray(b,np.int64).reshape(len(M),-1); R,pv=rref(np.concatenate([M,b],1))
    if len(pv) and pv[-1]>=n: return None,None
    x=np.zeros((n,b.shape[1]),np.int64); x[pv]=R[:,n:]; return x,null(M)
def inv(a): return pow(int(a)%P,-1,P)
IV=np.array([0]+[pow(i,-1,P) for i in range(1,200)],dtype=np.int64)
def reduce_basis(V): return rref(V)[0]
def forest_spans(A,D):
    """F[d]: basis (rows) of the span of (stage vector, coefficient of t^d) of all forests with d vertices, d=0..D. Trees of size d: T[d]."""
    n=len(A); F=[np.ones((1,n+1),np.int64)]; T=[None]
    for d in range(1,D+1):
        W=F[d-1]; T.append(np.concatenate([mul(W[:,:n].copy(),A.T.copy()),W[:,n:]*IV[d]%P],1)); V=np.zeros((0,n+1),np.int64)
        for i in range(1,d+1):
            X=(T[i][:,None,:]*F[d-i][None,:,:]%P).reshape(-1,n+1); V=reduce_basis(np.concatenate([V,X]))
        F.append(V)
    return F,T
def classical_order(A,b,N):
    """largest p <= N such that all rooted-tree conditions up to order p hold (all trees, by spans of forests)"""
    n=len(A); F,_=forest_spans(A,N-1)
    for d in range(N):
        if ((mul(F[d][:,:n].copy(),np.asarray(b,np.int64)[:,None])[:,0]*(d+1)-F[d][:,n])%P).any(): return d
    return N
def functionals(F,j,n,rows=None):
    """all pairs (row g, mu) with g w = mu(t^d) c_w for all forests w of degree d <= j: basis, columns g | mu_0..mu_j"""
    E=[]
    for d in range(j+1): M=np.zeros((len(F[d]),n+j+1),np.int64); M[:,:n]=F[d][:,:n]; M[:,n+d]=(-F[d][:,n])%P; E.append(M)
    return null(np.concatenate(E))
