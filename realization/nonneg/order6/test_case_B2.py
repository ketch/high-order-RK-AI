"""Soundness test of case_B2.excluded: boxes of random size around random points. If a box is excluded, then at the point either one of the
conditions on the means fails or the sum for K = 4 is positive (direct floating-point evaluation with other formulas). Argument: number of trials."""
import numpy as np, itertools, sys
from case_B2 import excluded, PERM
rng=np.random.default_rng(1)
def direct(x,perm,e):
    """x: 4 nodes; returns (conditions without S ok, S upper bound <= 0 possible)"""
    J=[np.polyval(np.polyint(np.polymul([1,0],np.poly([x[k] for k in range(4) if k!=i]))),1) for i in range(4)]; w=[J[i]/(x[i]*np.prod([x[i]-x[k] for k in range(4) if k!=i])) for i in range(4)]
    if min(w)<=0: return False,None
    P=perm[0]; lam=x[P]*J[P]*(x[e]-2*x[P]/3)
    if lam>=0 or x[P]>2*x[e]: return False,None
    E=[2*x[i]/3+lam/(x[i]*J[i]) for i in range(4)]; av=[e]; lo=[None]*4; lo[P]=x[e]**2
    for st,new in zip(perm[1:],perm[:3]):
        av.append(new); N=np.array(sorted(set(av))); X=x[N]
        if not(X[0]<=E[st]<=X[-1] and x[st]<=2*E[st]): return False,None
        b=X[X<=E[st]].max(); a=X[X>=E[st]].min(); lo[st]=(a+b)*E[st]-a*b if a>b else E[st]**2
    S=sum(w[i]*x[i]**2*(lo[i]-x[i]**2/2)*(x[3]-x[i]) for i in range(3)); return True,S
cnt=np.zeros(4,int)
for trial in range(int(sys.argv[1]) if len(sys.argv)>1 else 12000):
    y=np.array([rng.random()*.3551,rng.random(),.8872+.1128*rng.random()])
    if y[1]<=y[0] or y[1]>=y[2]: continue
    q=lambda k: np.polyval(np.polyint(np.polymul([1]+[0]*k,np.poly(y))),1)
    x3=q(2)/q(1)
    if not y[1]<x3<y[2]: continue
    x=np.array([y[0],y[1],x3,y[2]]); perm=PERM[rng.integers(24)]; e=perm[3]; h=10**rng.uniform(-6,-1)*rng.random((3,2)); B=np.stack([y-h[:,0],y+h[:,1]],axis=1)[None]; B[0,:,0]=np.maximum(B[0,:,0],0); B[0,2,1]=min(1,B[0,2,1])
    ex=excluded(B,perm,e,False)[0]; ok,S=direct(x,perm,e); cnt[0]+=1; cnt[1]+=ok; cnt[2]+=ex; cnt[3]+=(ok and not ex)
    assert not(ex and ok and S<=0)
    if ex and ok: assert S>0
print('points',cnt[0],'hull conditions hold',cnt[1],'boxes excluded',cnt[2],'hull ok and box kept',cnt[3])
