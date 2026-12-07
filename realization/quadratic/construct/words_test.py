"""Second test without the stacked basis: every word separately, plain Python integers. python3 words_test.py"""
from check_family import *
def words(A,b,k):
    n=len(A); A=[[(j,int(x)) for j,x in enumerate(r) if x] for r in A]; c=[sum(x for _,x in r)%P for r in A]; b=[int(x) for x in b]
    lev=[([1]*n,1)]; bad=[0]*(k+1); 
    for L in range(k+1):
        for x,q in lev: bad[L]+= (sum(u*v for u,v in zip(b,x))-q*inv(L+1))%P!=0        # polynomial q t^L
        if L<k: lev=[y for x,q in lev for y in (([sum(a*x[j] for j,a in r)%P for r in A],q*inv(L+1)%P),([u*v%P for u,v in zip(c,x)],q))]
    return bad
for e,e2 in ((3,3),(4,4),(5,4),(5,5)):
    M,b,k=join(system(e),e,system(e2,'b'),e2); print(f"order {k+1}, {len(M)} stages: number of violated conditions with |w| = 0..{k+1}:",words(M,b,k+1),flush=True)
