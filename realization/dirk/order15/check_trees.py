"""All rooted trees of orders 1..P (and order P+1 as a control) from a tableau file only. Shares no code with the construction.
A tree of order m is a root with a multiset of m-1 further vertices in branches. Condition: b . Phi(tree) = 1/gamma(tree).
usage: check_trees.py FILE P [DIGITS] [perturb]   (perturb: changes two entries of row 15 by 1e-12 and keeps the row sum: must fail)"""
import sys
from mpmath import mp, mpf, nstr
P=int(sys.argv[2]); mp.dps=int(sys.argv[3]) if len(sys.argv)>3 else 100; a={}; b={}
for l in open(sys.argv[1]):
    q=l.split()
    if q and q[0]=='a': a[int(q[1])-1,int(q[2])-1]=mpf(q[3])
    if q and q[0]=='b': b[int(q[1])-1]=mpf(q[2])
n=len(b); assert all(j<=i for i,j in a) and max(i for i,j in a)==n-1; B=[b[i] for i in range(n)]
if len(sys.argv)>4: a[14,6]+=mpf(10)**-12; a[14,8]-=mpf(10)**-12
A=[[a.get((i,j),mpf(0)) for j in range(i+1)] for i in range(n)]
count=[0,1,1,2,4,9,20,48,115,286,719,1842,4766,12486,32973,87811,235381]       # A000081
dot=lambda u,v: mp.fdot(u,v)
# forests[m]: list of (column, gamma factor) of multisets of trees with m vertices, built by adding trees in a fixed linear order
trees=[]; F=[[] for _ in range(P+2)]; F[0]=[([mpf(1)]*n,1,0)]     # third entry: index of the largest tree used + 1
print('stages',n,'digits',mp.dps,flush=True); total=0; worst=mpf(0)
for m in range(1,P+2):
    new=F[m-1]; assert len(new)==count[m]; res=[abs(dot(B,x)*(g*m)-1) for x,g,_ in new]
    w=max(res); bad=sum(r>mpf(10)**(-mp.dps//2) for r in res); total+=len(new)
    print(f'order {m}: {len(new)} trees, violated {bad}, largest |gamma b Phi - 1| = {nstr(w,4)}',flush=True)
    if m==P+1: break
    worst=max(worst,w); print(f'   orders 1..{m}: {total} trees, largest {nstr(worst,4)}') if m==P else None
    # the new trees of order m enter every forest: update F[k], k = m..P, in which they are the largest trees
    T=[([dot(A[i],x[:i+1]) for i in range(n)],g*m) for x,g,_ in new] if m<=P else []
    for t,(u,gu) in enumerate(T):
        idx=len(trees); trees.append(m)
        for k in range(P,m-1,-1):                      # number of copies j >= 1 of this tree
            for j in range(1,k//m+1):
                base=[f for f in F[k-j*m] if f[2]<=idx]
                if not base: continue
                for x,g,_ in base:
                    y=x
                    for _r in range(j): y=[p*q for p,q in zip(y,u)]
                    F[k].append((y,g*gu**j,idx+1))
