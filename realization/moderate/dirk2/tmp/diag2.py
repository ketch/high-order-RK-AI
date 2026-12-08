import sys, json; sys.path.insert(0,'..')
import numpy as np, mpmath as mp
mp.mp.dps=60; M=mp.mpf
from assemble import first_block; from refine import Sys, refine; from seed10 import load; from endblock20 import core_order20
def words(A,rows,L,N=40):
    """rows: list of (row, coefficient functional on P): max defect of row w1 - functional(w^) over words of length L"""
    rng=np.random.default_rng(L); s=len(A); c=A.sum(1); w=[M(0)]*len(rows)
    for _ in range(N):
        v=np.array([M(1)]*s); f=[M(1)]
        for t in rng.integers(0,2,L):
            if t: v=A@v; f=[M(0)]+[q/(i+1) for i,q in enumerate(f)]
            else: v=c*v; f=[M(0)]+f
        for i,(r,g) in enumerate(rows): w[i]=max(w[i],abs(r@v-g(f)))
    return [mp.nstr(t,2) for t in w]
d=json.load(open(sys.argv[1])); C=core_order20((-1,1)); print('end block')
A,lab,nodes=C['A'],C['lab'],C['nodes']; n=18; e=np.array([[M(int(i==j)) for j in range(n)] for i in range(n)],dtype=object)
ev=lambda x:(lambda f: mp.polyval(f[::-1],x)); co=lambda j:(lambda f: f[j] if j<len(f) else M(0))
for L in range(5,11): print(L,'Pi',words(A,[(C['Pi'][j],co(j)) for j in range(9)],L),'means',words(A,[(sum(e[i] for i in range(n) if lab[i]==l)/lab.count(l),ev(nodes[l])) for l in C['means']],L))
phys=[1-v for v in nodes]; near=lambda t: min(phys,key=lambda v:abs(v-t)); a=near(d['a']); tg=[near(t) for t in d['targets']]
S=Sys(10,d['steers'],9,tg,a); x,_,_=refine(S,d['x'],verbose=False); As,bs=load(); Af,Pf,mk,w=first_block(As,bs,10,a,d['steers'],9,tg,x); n=len(Af); e=np.array([[M(int(i==j)) for j in range(n)] for i in range(n)],dtype=object)
print('first block'); 
for L in range(5,12): print(L,'Pi',words(Af,[(Pf[j],co(j)) for j in range(10)],L),'marks',words(Af,[(e[m],ev(t)) for m,t in zip(mk,[a]+tg)],L))
