"""Exact rooted-tree check of the Stepanov seed and its live-stage valuation."""
from pathlib import Path
import os, sys
root=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(root/'cgpt/order21'))
from exact import seed,Q
os.chdir(root)
A,b=seed()
c=[sum(r,Q(0)) for r in A]
live=[i for i,bi in enumerate(b) if bi]
# A forest at the root is represented by a nondecreasing tuple of tree IDs.
sizes=[]; gamma=[]; stage=[]
def forests(n,minid=0):
    if n==0:
        yield ()
        return
    for j in range(minid,len(sizes)):
        if sizes[j]>n:break
        for tail in forests(n-sizes[j],j):yield (j,)+tail
from math import prod
for n in range(1,11):
    for children in list(forests(n-1)):
        g=n*prod(gamma[j] for j in children)
        f=[prod((stage[j][i] for j in children),start=Q(1)) for i in range(len(A))]
        assert not(g*sum((v*w for v,w in zip(b,f)),Q(0))-1)
        u=[sum((v*w for v,w in zip(r,f)),Q(0)) for r in A]
        if n<=4:assert all(not(g*u[i]-c[i]**n) for i in live)
        gamma.append(g);sizes.append(n);stage.append(u)
print('All',len(sizes),'rooted-tree conditions through order 10 hold; all live-stage defects through degree four vanish.')
