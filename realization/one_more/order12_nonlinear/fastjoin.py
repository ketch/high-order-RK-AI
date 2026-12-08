"""join() on a selected set of words (chosen once by column-pivoted QR of the transposed full system)."""
import numpy as np, scipy.linalg as sl
import build as Bd
_S={}
def select(A1,c1,B,d,extra=60):
    n1,n2=len(c1),len(d); P=np.eye(n2)[::-1]; A2=P@B.T@P; c2=(1-d)[::-1]; nu=n1+n2+n1*n2
    M,r=system(A1,c1,A2,c2,None); sc=np.abs(M).max(1); M=M/sc[:,None]; M=M/np.linalg.norm(M,axis=0)
    q=sl.qr(M.T,pivoting=True,mode='r')[1]; keep=sorted(q[:nu]); rng=np.random.default_rng(0); keep=sorted(set(keep)|set(rng.choice(len(M),extra,replace=False)))
    return [k for k in keep if k<4095]
def wordindex(Lmax=11):
    # order of system(): level l: first half = A w, second half = C w, w in order of level l-1
    W=[[()]]
    for l in range(Lmax): W.append([(0,)+w for w in W[-1]]+[(1,)+w for w in W[-1]])
    return W
def plan(keep):
    W=wordindex(); allw=[w for l in W for w in l]; need=set()
    for k in keep:
        w=allw[k]
        for i in range(len(w)+1): need.add(w[i:])
    lev=[sorted(w for w in need if len(w)==l) for l in range(12)]; idx=[{w:i for i,w in enumerate(l)} for l in lev]
    steps=[]
    for l in range(1,12):
        steps.append((np.array([idx[l-1][w[1:]] for w in lev[l]],int),np.array([w[0]==0 for w in lev[l]],bool)))
    kw=set(allw[k] for k in keep); out=[np.array([i for i,w in enumerate(l) if w in kw],int) for l in lev]
    return steps,out
def system(A1,c1,A2,c2,pl):
    n1,n2=len(c1),len(c2); nu=n1+n2+n1*n2; w=1/np.arange(1,14.)
    X=np.ones((1,n1)); L=np.zeros((1,n2,nu)); L[0,:,n1:n1+n2]=np.eye(n2); Pl=np.zeros((1,13)); Pl[0,0]=1; rows=[];rhs=[]
    I,Jx=np.meshgrid(range(n2),range(n1),indexing='ij'); col=n1+n2+I*n1+Jx
    for l in range(12):
        o=slice(None) if pl is None else pl[1][l]
        E=L[o].sum(1); E[:,:n1]+=X[o]; rows.append(E); rhs.append(Pl[o]@w)
        if l==11: break
        if pl is None: sa=np.concatenate([np.arange(len(X))]*2); ia=np.arange(len(sa))<len(X)
        else: sa,ia=pl[0][l]
        X0,L0,P0=X[sa],L[sa],Pl[sa]; X=X0*c1; L=c2[None,:,None]*L0; Pl=np.zeros_like(P0); Pl[:,1:]=P0[:,:-1]
        if ia.any():
            X[ia]=X0[ia]@A1.T; LA=np.tensordot(L0[ia],A2,axes=(1,1)).transpose(0,2,1)
            XX=X0[ia]; LA[:,I,col]+=XX[:,Jx]; L[ia]=LA; Pl[ia,1:]=P0[ia][:,:-1]/np.arange(1,13)
    E=np.zeros((n2,nu)); E[I,col]=1; E[:,n1:n1+n2]+=A2-np.diag(c2); rows.append(E); rhs.append(np.zeros(n2))
    return np.concatenate(rows),np.concatenate(rhs)
def join(A1,c1,B,d):
    n1,n2=len(c1),len(d); P=np.eye(n2)[::-1]; A2=P@B.T@P; c2=(1-d)[::-1]; nu=n1+n2+n1*n2
    if (n1,n2) not in _S: _S[n1,n2]=plan(select(A1,c1,B,d))
    M,r=system(A1,c1,A2,c2,_S[n1,n2]); sc=np.abs(M).max(1); M=M/sc[:,None]; r=r/sc; cs=np.linalg.norm(M,axis=0); M=M/cs
    Q,R=np.linalg.qr(M); z=sl.solve_triangular(R,Q.T@r); e=r-M@z; z=z+sl.solve_triangular(R,Q.T@e); res=np.abs(r-M@z).max()
    dR=np.abs(np.diag(R)); z=z/cs; b1,e2,Km=z[:n1],z[n1:n1+n2],z[n1+n2:].reshape(n2,n1)
    A=np.zeros((n1+n2,)*2); A[:n1,:n1]=A1; A[n1:,:n1]=Km/e2[:,None]; A[n1:,n1:]=A2*e2[None,:]/e2[:,None]
    return A,np.concatenate([b1,e2]),np.concatenate([c1,c2]),(res,107,dR.min()/dR.max(),e2)
Bd.join_full=Bd.join; Bd.join=join
