# U0 part of case (C): line of solutions for given (s,e,phi). returns feasible samples
import numpy as np, itertools, sys
from cu import nodes,U
def lines(x,b,e,phi):
    n=len(x); p,q,l=x.T; nd=np.c_[e,p,q]; M=np.zeros((n,11,12)); R=np.zeros((n,11)); mom=lambda k:1/((k+1)*(k+2))
    m0=mom(3)-(p+q)*mom(2)+p*q*mom(1); m1=mom(4)-(p+q)*mom(3)+p*q*mom(2); B=.5-phi; A=.5+phi*m1/m0
    for c,(i,k) in enumerate(U):
        t=nd[:,k]; M[:,2*i,c]=t; M[:,2*i+1,c]=t*t; M[:,6,c]=t**3; M[:,7,c]=x[:,i]*t**3; M[:,8,c]=t**4
        if k in(0,1): M[:,9+k,c]=x[:,i]-A-B*e[:,k]
    for i in range(3): R[:,2*i]=b[:,i]*x[:,i]**2/2; R[:,2*i+1]=b[:,i]*x[:,i]**3/3
    R[:,6]=1/20; R[:,7]=1/24; R[:,8]=1/30
    # null vector and particular solution through SVD
    u,sv,vt=np.linalg.svd(M); N=vt[:,11]; S0=np.einsum('nji,nj->ni',vt[:,:11],np.einsum('nij,ni->nj',u,R)/sv)
    # a0 as extra coordinates
    ext=lambda S,c: np.c_[S,np.stack([c*b[:,i]*x[:,i]-S[:,[j for j in range(12) if U[j][0]==i]].sum(axis=1) for i in range(3)],axis=1)]
    S=ext(S0,1); D=ext(N,0)
    with np.errstate(all='ignore'): r=-S/D
    lo=np.where(D>0,r,-np.inf).max(axis=1); hi=np.where(D<0,r,np.inf).min(axis=1)
    return S,D,lo,hi,A,B,sv[:,10]
def sample(perm,N,rng,esort=True):
    s=np.r_[rng.standard_cauchy(N)*1.5]; s=s[s>=-.75]; X,w=nodes(s); n=len(s)
    e=np.sort(np.c_[X[:,0]*rng.random(n)*.6667,rng.random((n,2))*np.where(rng.random(n)<.8,1.,X[:,2]*1.2)[:,None]],axis=1); phi=rng.normal(size=n)*.4
    pl=list(perm); x=X[:,pl]; b=w[:,pl]; S,D,lo,hi,A,B,sv=lines(x,b,e,phi); ok=(lo<hi)&(sv>1e-9)
    t=lo+(hi-lo)*rng.random(len(lo)); Z=(S+t[:,None]*D)[ok]
    return dict(n=n,s=s[ok],x=x[ok],b=b[ok],e=e[ok],phi=phi[ok],S=Z,A=A[ok],B=B[ok],beta=np.stack([Z[:,[c for c in range(12) if U[c][1]==k]].sum(axis=1) for k in range(5)],axis=1))
if __name__=='__main__':
    rng=np.random.default_rng(0)
    for perm in itertools.permutations(range(3)):
        d=[sample(perm,40000,rng) for _ in range(6)]; P=np.concatenate([np.c_[z['s'],z['x'],z['e'],z['phi'],z['beta'],z['A'],z['B']] for z in d])
        print(perm,sum(z['n'] for z in d),len(P))
        if len(P): print('  min',P.min(axis=0).round(3).tolist()); print('  max',P.max(axis=0).round(3).tolist(),flush=True)
