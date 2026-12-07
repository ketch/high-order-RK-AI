"""The construction of Theorems 1-3 of NOTES.md literally: plain pipelines in generations, with no optimized sequences, and the endpoint step with I = 0.
python3 theorem_test.py PMIN PMAX [STEP]: builds, compares the number of stages with the formula, tests all trees up to order min(p+1,10) and the series order."""
from plans import *
from series import series_order
import time
Tr=lambda m:m*(m+1)//2
def r(i):
    x=0
    while Tr(x)<i: x+=1
    return x
def Delta(q,K): return sum(r(i) for i in range(q+1,K+1))+(Tr(r(K)-1) if K>q else 0)
def Dplain(n):
    """(stages, list of (q,K)) minimized over the generations; formula D(K+1) = D(q) + q + Delta(q,K)"""
    if n not in MEMO: MEMO[n]=min((Dplain(q)[0]+q+Delta(q,n-1),Dplain(q)[1]+[(q,n-1)]) for q in range(max(1,(n-1)//2),n))
    return MEMO[n]
ZEROS={}; MEMO={1:(1,[]),2:(2,[(0,1)])}
def pipeline(s,q,K,fixed={}):
    """layers n = q+1..h on the front q; psi_n = nu J^{h-n}; stage i of layer n has order min(i,K) and functional psi_n p_i"""
    if K==q: return
    h=K+r(K)-1; nu=rndvec(s.rnd,h+1); front=lambda n:max(q,sum(1 for i in range(1,K+1) if i+r(i)-1<=n)); f=q; psi={h:nu}
    for n in range(h-1,q,-1): psi[n]=psi[n+1][1:]*IV[1:n+2]%P                                   # psi_n(t^d) = psi_{n+1}(t^{d+1})/(d+1)
    for n in range(q+1,h+1):
        xs=[fixed.get(s.n+a,s.rnd.randrange(1,P)) for a in range(n-f)]; ps=suffix_products(xs); rr=None
        for a,x in enumerate(xs): i=f+1+a; o=min(i,K); rr=s.stage(x,o,functional(psi[n],ps[a+1],o),None if rr is None else (-rr)%P)
        f=front(n); assert rank(s.table(f,s.q+1)[0])==f+1,"functionals dependent"
    assert f==K
def first(n,seed):
    s=NL(1500,seed)
    for q,K in Dplain(n)[1]:
        assert K<=2*q+1; s.q=q
        for _ in range(q): s.stage(*(lambda x:(x,q,powers(x,q+1)))(s.rnd.randrange(1,P)))
        pipeline(s,q,K)
    return s
def second(e):
    def f(psi,seed,nodes):
        fixed={}
        for _ in range(2):                             # stages with rho_s = 0 (unit columns in F_e) get nodes of the pool; the theorem avoids them with free stages
            s=NL(1500,seed); s.linear=True; s.q=-1; pipeline(s,0,e,fixed); G,R,_=s.table(e); rho=mulmod(solve_left(G,psi(e+1))[None,:],R)[0]
            Z=[i for i in range(s.n) if rho[i]==0]; ZEROS[e]=len(Z)
            if sorted(fixed)==Z: break
            assert not fixed and 0 not in Z and len(Z)<len(nodes); fixed={i:(1-nodes[-1-a])%P for a,i in enumerate(Z)}
        return s.matrix(),s.c,s.z,rho,e
    return f
def count(p): n=(p-1)//2; e=p-n-2; return Dplain(n)[0]+n+1+Delta(0,e)
if __name__=="__main__":
    a,b=map(int,sys.argv[1:3])
    for p in range(a,b+1,int(sys.argv[3]) if len(sys.argv)>3 else 1):
        n=(p-1)//2; e=p-n-2; s,_=attempt(lambda x:first(n,x),range(5)); assert s and s.n==Dplain(n)[0]; d=test_dense(s.matrix(),s.dense(n-1),min(n,9)); assert not any(d)
        R,sd=attempt(lambda x:endpoint(s,n,[0],0,second(e),x),range(5)); assert R,sd; A,w,pp=R; assert pp==p and len(A)==count(p)
        f=test_end(A,w,p+1) if p<10 else []; o=series_order(A,w,p); assert o==p and not any(f[:p]); print("order",p,"stages",len(A),"generations",Dplain(n)[1],"failing trees",f,"series order",o,"zeros of rho",ZEROS.get(e,0),flush=True)
    for p in (100,1000,10000): print(p,"formula",count(p) if p<2000 else '',"" if p>2000 else "ratio to p^(3/2): %.3f"%(count(p)/p**1.5))
