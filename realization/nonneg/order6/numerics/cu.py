# case (C): U0 part, explicit solution (12x12) for given (s,e1<e2<e3,phi), batch
import numpy as np, itertools
from cc import AB
def nodes(s):
    M=np.zeros((len(s),3,3)); M[:,0,0]=(60+10*s)/35; M[:,0,1]=-(30+12*s)/35; M[:,0,2]=(4+3*s)/35; M[:,1,0]=1; M[:,2,1]=1
    r=np.sort(np.linalg.eigvals(M).real,axis=1)
    w=np.zeros_like(r)
    for i in range(3):
        o=[k for k in range(3) if k!=i]; a,b=r[:,o[0]],r[:,o[1]]; w[:,i]=(1/4-(a+b)/3+a*b/2)/(r[:,i]*(r[:,i]-a)*(r[:,i]-b))
    return r,w
U=[(0,k) for k in range(3)]+[(1,k) for k in range(4)]+[(2,k) for k in range(5)]
def solveU(x,b,e,phi):
    n=len(x); p,q,l=x.T; nd=np.c_[e,p,q]; M=np.zeros((n,12,12)); R=np.zeros((n,12))
    I=lambda f: f  # moments of (1-t)t(t-p)(t-q) and times t
    def mom(k): return 1/((k+1)*(k+2))
    m0=mom(3)-(p+q)*mom(2)+p*q*mom(1); m1=mom(4)-(p+q)*mom(3)+p*q*mom(2)
    B=.5-phi; A=.5+phi*m1/m0
    for c,(i,k) in enumerate(U):
        t=nd[:,k]; M[:,2*i,c]=t; M[:,2*i+1,c]=t*t; M[:,6,c]=t**3; M[:,7,c]=x[:,i]*t**3; M[:,8,c]=t**4
        if k<3: M[:,9+k,c]=x[:,i]-A-B*e[:,k]
    for i in range(3): R[:,2*i]=b[:,i]*x[:,i]**2/2; R[:,2*i+1]=b[:,i]*x[:,i]**3/3
    R[:,6]=1/20; R[:,7]=1/24; R[:,8]=1/30
    S=np.linalg.solve(M,R[:,:,None])[:,:,0]
    a0=np.stack([b[:,i]*x[:,i]-S[:,[c for c in range(12) if U[c][0]==i]].sum(axis=1) for i in range(3)],axis=1)
    beta=np.stack([S[:,[c for c in range(12) if U[c][1]==k]].sum(axis=1) for k in range(5)],axis=1)
    return S,a0,beta,A,B
if __name__=='__main__':
    rng=np.random.default_rng(0)
    for perm in itertools.permutations(range(3)):
        P=[];tot=0
        for rep in range(6):
            N=60000; s=np.r_[rng.standard_cauchy(N)*1.5]; s=s[s>=-.75]; X,w=nodes(s); n=len(s)
            e=np.sort(np.c_[X[:,0]*rng.random(n)*.6667,rng.random((n,2))*np.where(rng.random(n)<.8,1.,X[:,2]*1.2)[:,None]],axis=1); phi=rng.normal(size=n)*.4
            pl=list(perm); S,a0,beta,A,B=solveU(X[:,pl],w[:,pl],e,phi); ok=(S.min(axis=1)>=0)&(a0.min(axis=1)>=0); tot+=n
            P.append(np.c_[s,X[:,pl],e,phi,beta,A,B][ok])
        P=np.concatenate(P); print(perm,tot,len(P)); 
        if len(P): print('  min',P.min(axis=0).round(3)); print('  max',P.max(axis=0).round(3),flush=True)
