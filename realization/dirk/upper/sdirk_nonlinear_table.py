"""SDIRK methods for nonlinear problems (Theorems 5 and 6).  python3 sdirk_nonlinear_table.py PMIN PMAX TREES
All rooted trees up to order min(p+1,TREES); power series for a random nonlinear system; order p+1 must fail."""
from nonlin import *
def count_levels(k0,U,K,mode):
    """stages of the levels k0..K, dim U(k0) = U"""
    n=0
    for k in range(k0,K):
        m=(k+1)//2 if mode=='rational' else (k+2)//2; a=min(U,m); n+=U; U=k+2-a
    return n+U
def D(n,mode,memo={}):
    """stages for dense order n, and the generations"""
    if (n,mode) in memo: return memo[n,mode]
    K=n-1; c=[]
    if K<=3: c.append((1 if K==0 else 1+count_levels(1,1,K,mode),[K]))
    for q in range(1,n):
        if q<=K<=2*q+1: d,g=D(q,mode); c.append((d+q+1+(count_levels(q+1,q+2,K,mode) if K>q else 0),g+[K]))
    memo[n,mode]=min(c); return memo[n,mode]
def N(e,mode): return (e+2)**2//4 if mode=='optimal' else max(1,(e+1)**2//4+e)
def plan(p,mode): return min((D(n,mode)[0]+n+1+N(p-n-2,mode),n) for n in range(1,p-1) if 0<=p-n-2<=n)
if __name__=="__main__":
    g=inv(5); tr=int(sys.argv[3])
    for p in range(int(sys.argv[1]),int(sys.argv[2])+1):
        out=[]
        for mode in ('optimal','rational'):
            c,n=plan(p,mode); e=p-n-2; gens=D(n,mode)[1]
            s,_=attempt(lambda sd:dense_sdirk(gens,g,sd,mode)); assert s.n==D(n,mode)[0],(s.n,D(n,mode))
            (A,b,pp),_=attempt(lambda sd:endpoint(s,n,g,build(e,g,sd,mode).matrix(),e,sd)); assert pp==p and len(A)==c and (np.diag(A)==g).all()
            o=series_order(A,b,p); t=tree_failures(A,b,min(p+1,tr)); assert o==p and not any(t[:p]) and (len(t)<=p or t[p]); out.append((c,n,e,gens,t[-1] if len(t)>p else None))
        q=(p+1)//2; low=q*(q+1)//2 if p%2==0 else (q*q+1)//2
        print("p %d lower bound %d | algebraic %d (n %d e %d, K's %s) | rational %d (n %d e %d, K's %s) | trees tested to order %d, violated at p+1: %s"%((p,low)+out[0][:4]+out[1][:4]+(min(p+1,tr),out[0][4])),flush=True)
