"""Classical order (all rooted trees, up to order 9) of the joined methods and of the single systems. python3 nonlinear_test.py"""
from check_family import *
from functools import lru_cache
NMAX=9
@lru_cache(None)
def trees(n):                                      # sorted tuples of subtrees
    def forests(m,mx):
        if m==0: yield (); return
        for k in range(min(m,mx[0]),0,-1):
            for i,t in enumerate(trees(k)):
                if (k,i)<=mx:
                    for f in forests(m-k,(k,i)): yield ((k,i),)+f
    return tuple(forests(n-1,(n-1,10**9)))
def cat(n,t): big=[(k,i) for k,i in t if k>1]; return len(big)<=1 and (not big or cat(big[0][0],trees(big[0][0])[big[0][1]]))
def orders(A,b):
    """number of violated conditions (caterpillar, other) for each order"""
    U={};D={};out=[]
    for n in range(1,NMAX+1):
        bad=[0,0]
        for i,t in enumerate(trees(n)):
            u=np.ones(len(A),dtype=I64); g=n
            for q in t: u=u*U[q][1]%P; g=g*D[q]%P
            D[n,i]=g; ok=(sum(int(x)*int(y) for x,y in zip(b,u))*g-1)%P==0
            if not ok: bad[0 if cat(n,t) else 1]+=1
            U[n,i]=(u,mul(A,u[:,None])[:,0] if n<NMAX else None)
        out.append(tuple(bad))
    return out
assert [len(trees(n)) for n in range(1,NMAX+1)]==[1,1,2,4,9,20,48,115,286]
def weights(A,e): S=stacked(A,e)[-1][0]; n=len(A); return solve_left(S[:,:n].T,mul(arr([[inv(d+1) for d in range(e+1)]]),S[:,n:].T))[0]
b=weights(known('cv'),4); print("control, Cooper-Verner matrix with weights of order 5 only:",orders(known('cv'),b)[:6])
for e,e2 in ((2,2),(3,3),(4,4),(5,5),(8,8),(10,10)):
    M,b,k=join(system(e),e,system(e2,'b'),e2); print(f"joined {e},{e2}: caterpillar order {k+1}, {len(M)} stages; violated (caterpillar, other) for orders 1..{NMAX}:",orders(M,b),flush=True)
for e in (8,10):
    for key in ('',):
        A=system(e); print(f"single system e={e}, {len(A)} stages, caterpillar order {e+1}:",orders(A,weights(A,e)))
