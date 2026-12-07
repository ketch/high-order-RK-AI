"""Independent test of admissibility, from the definitions only: input A (mod P). Does not use build.py's data.
Stack the column w(A,C)1 over the coefficients of w(J,t)1; A is admissible at k iff stacking does not increase the rank."""
import numpy as np
P=2**31-1
def mulA(A,X):                                # A X mod P (split A to stay below 2^63)
    hi=(A>>16).astype(np.float64); lo=(A&0xffff).astype(np.float64)
    Xh=(X>>16).astype(np.float64); Xl=(X&0xffff).astype(np.float64)   # products < 2^32, sums < 2^53 for n < 2^21
    f=lambda M:np.fmod(M,P).astype(np.int64)
    hh=f(hi@Xh); m=f(hi@Xl+lo@Xh); ll=f(lo@Xl)
    return (((hh<<16)%P+m)%P*65536%P+ll)%P
class Echelon:                                # reduced rows, processed in batches
    def __init__(s,width): s.R=np.zeros((0,width),dtype=np.int64); s.piv=[]
    def add(s,V):                             # returns a basis (rows) of the new part
        V=V%P
        if s.piv: V=(V-mulA(V[:,s.piv],s.R))%P
        new=[]; W=V.copy(); piv=[]; r=0
        for j in range(W.shape[1]):
            if r==W.shape[0]: break
            nz=np.nonzero(W[r:,j])[0]
            if not len(nz): continue
            q=r+int(nz[0]); W[[r,q]]=W[[q,r]]; W[r]=W[r]*pow(int(W[r,j]),-1,P)%P
            f=W[:,j].copy(); f[r]=0; idx=np.nonzero(f)[0]
            if len(idx): W[idx]=(W[idx]-f[idx,None]*W[r][None,:])%P
            piv.append(j); r+=1
        W=W[:r]
        if r and s.piv: s.R=(s.R-mulA(s.R[:,piv],W))%P
        s.R=np.concatenate([s.R,W]); s.piv+=piv
        return W
def admissible(A,kmax):
    """Returns list over k of (dim E_k, admissible at k), and the stacked echelon at kmax."""
    n=len(A); assert not np.triu(A).any(); c=np.array([int(sum(map(int,r))%P) for r in A],dtype=np.int64)
    w=kmax+1; iv=np.array([0]+[pow(d,-1,P) for d in range(1,w+1)],dtype=np.int64)
    X=np.zeros((1,n+w),dtype=np.int64); X[0,:n]=1; X[0,n]=1
    S=Echelon(n+w); new=S.add(X); out=[]
    for k in range(kmax+1):
        if k:
            x=new[:,:n]; q=new[:,n:]; assert not q[:,w-1].any() or k==kmax+1
            Ax=mulA(A,x.T).T; Cx=x*c%P
            Jq=np.zeros_like(q); Jq[:,1:]=q[:,:-1]*iv[1:w]%P; tq=np.zeros_like(q); tq[:,1:]=q[:,:-1]
            new=S.add(np.concatenate([np.concatenate([Ax,Jq],1),np.concatenate([Cx,tq],1)]))
        out.append((len(S.piv),all(p<n for p in S.piv)))   # pivots are taken at the stages first
    return out,S,c
