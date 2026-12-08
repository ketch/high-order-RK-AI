"""Forward part: seed of order q, stages S (order K-1, node s1), T (order K, s2), H (order K, s3), marks x1,x2(,x3).
H=I_x1, T=I_x2-h1 I_x1-h2 E_x1.  python3 fwd.py K nstarts seed"""
import numpy as np, sys
from scipy.optimize import fsolve
from polysolve import seedU,Jp,tx,norm,cut
Q={6:6,7:8,8:10}
I_=lambda x,n:np.array([x**(d+1)/(d+1) for d in range(n)]); E_=lambda x,n:np.array([x**d for d in range(n)])
def U1(K,s1):
    """U(K-1) after S (2-dimensional)"""
    U=seedU(Q[K],K+1); S=np.array([Jp(u) for u in U[K-2]]+[tx(u,s1) for u in U[K-2]]); assert len(U[K-2])==1 and len(U[K-1])==3
    L=np.array(U[K-1]); # S in span L: T functional on the 3-dim space with kernel = span(S)
    q,_=np.linalg.qr(S.T); return [q[:,0],q[:,1]],U
def eqs(v,K,s1,L,full=False):
    x1,x2,h1,h2,s2=v; n=K+1; T=I_(x2,n)-h1*I_(x1,n)-h2*E_(x1,n); r=[]
    for u in L: r+= [T@Jp(u),T@tx(u,s2)]
    t=[T[:K]@u for u in L]; w=norm(t[1]*L[0]-t[0]*L[1]); g=Jp(Jp(w)); r.append(np.polyval(g[::-1],x1))
    if full: return np.array(r),T,w
    return np.array(r)*50
def solve(K,s1,v0):
    L,U=U1(K,s1); v,info,ier,_=fsolve(eqs,v0,args=(K,s1,L),full_output=True,xtol=1e-14)
    r,T,w=eqs(v,K,s1,L,True)
    if abs(r).max()>1e-13*max(1,np.linalg.norm(T)): return None
    x1,x2,h1,h2,s2=v
    if min(abs(x1),abs(x2),abs(x1-x2))<1e-3 or (K!=6 and min(abs(x1-1),abs(x2-1))<1e-3) or np.linalg.norm(T)<1e-6: return None
    H=I_(x1,K+1); s3=(H[1:K+1]@w)/(H[:K]@w)
    if abs(H[:K]@w)<1e-12: return None
    UK=U[K]
    for f in (T,H): UK=cut(UK,f)
    c1=max(abs(I_(x1,K+1)@u) for u in UK); UK=cut(UK,E_(x1,K+1)); c2=max(abs(I_(x2,K+1)@u) for u in UK); UK=cut(UK,E_(x2,K+1)); x3=None
    if K in(6,8):
        g=Jp(UK[0]); den=np.array([0,0,1.0])
        for y in ([1.0] if K==8 else [])+[x1,x2]: den=np.convolve(den,[y*y,-2*y,1])
        q,R=np.polydiv(g[::-1],den[::-1]); x3=-q[1]/q[0]
    return dict(s1=s1,s2=s2,s3=s3,x1=x1,x2=x2,x3=x3,h1=h1,h2=h2,chk=max(c1,c2),T=np.linalg.norm(T))
if __name__=='__main__':
    K=int(sys.argv[1]); rng=np.random.default_rng(int(sys.argv[3])); import warnings; warnings.filterwarnings('ignore'); seen=[]
    for t in range(int(sys.argv[2])):
        s1=[.3,.5,.8,1.2,-.3][t%5]
        r=solve(K,s1,np.concatenate([rng.uniform(-.5,2,2),rng.normal(size=2),rng.uniform(-.5,2,1)]))
        if r and not any(abs(r['x1']-a['x1'])+abs(r['x2']-a['x2'])+abs(r['s1']-a['s1'])<1e-6 for a in seen): seen.append(r); print({k:(round(float(x),6) if x is not None else None) if k!='chk' else '%.0e'%x for k,x in r.items()})
