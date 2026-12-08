"""Forward part with S and T at the same node s, T((t-s)q)=0 (isolated solutions, see ffcount.py). python3 fwd2.py K"""
import numpy as np, sys
from scipy.optimize import fsolve
from polysolve import seedU,Jp,tx,norm,cut
from fwd import Q,I_,E_
def F(v,K,q):
    s,x1,x2,h1,h2=v; n=K+1; T=I_(x2,n)-h1*I_(x1,n)-h2*E_(x1,n); w=tx(q,s); g=Jp(Jp(w))
    return np.array([T[:K]@w,T@Jp(Jp(q)),T@tx(Jp(q),s),T@tx(w,s),np.polyval(g[::-1],x1)])*1e3
if __name__=='__main__':
    import warnings; warnings.filterwarnings('ignore')
    K=int(sys.argv[1]); U=seedU(Q[K],K+1); q=U[K-2][0]; rng=np.random.default_rng(3); seen=[]
    for t in range(20000):
        v,info,ier,_=fsolve(F,np.concatenate([rng.uniform(-1,2,3),rng.normal(size=2)]),args=(K,q),full_output=True,xtol=1e-14)
        s,x1,x2,h1,h2=v
        if abs(info['fvec']).max()>1e-11 or min(abs(x1),abs(x2),abs(x1-x2),abs(x1-1),abs(x2-1))<.02 or max(abs(v))>30: continue
        if any(abs(v-a).max()<1e-5 for a in seen): continue
        sv=np.linalg.svd(info['fjac'])[1]; seen.append(v); UK=U[K]; T=I_(x2,K+1)-h1*I_(x1,K+1)-h2*E_(x1,K+1)
        for f in (T,I_(x1,K+1),E_(x1,K+1),E_(x2,K+1)): UK=cut(UK,f)
        g=Jp(UK[0]); den=np.array([0,0,1.0])
        for y in [1.0,x1,x2]: den=np.convolve(den,[y*y,-2*y,1])
        qq,R=np.polydiv(g[::-1],den[::-1]); print("s",s,"x1",x1,"x2",x2,"h",h1,h2,"x3",-qq[1]/qq[0] if len(qq)>1 else None,"rem",abs(R).max(),"T on U(K)",abs(np.array([T@u for u in U[K]])).max())
