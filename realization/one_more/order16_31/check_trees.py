"""Independent test of a tableau file (lines 'a i j v', 'b i v'): all rooted trees, mpmath; imports nothing from the construction.
Trees as nested canonical tuples (level-by-level grafting), density gamma computed from the definition.  usage: python3 check_trees.py FILE DIGITS [ORDER+1]"""
import sys
from mpmath import mp,mpf
mp.dps=int(sys.argv[2]); N=int(sys.argv[3]) if len(sys.argv)>3 else 13
a={};b={}
for l in open(sys.argv[1]):
    w=l.split()
    if l[0]=='#' or not w: continue
    if w[0]=='a': a[int(w[1]),int(w[2])]=mpf(w[3]); assert int(w[2])<int(w[1]),'not explicit'
    else: b[int(w[1])]=mpf(w[2])
s=max(b); R=[[(j,a[i,j]) for j in range(1,i) if (i,j) in a] for i in range(1,s+1)]; b=[b.get(i,mpf(0)) for i in range(1,s+1)]
# graft a leaf at every vertex
def graft(t):
    yield tuple(sorted(t+((),)))
    for i in range(len(t)):
        if i and t[i]==t[i-1]: continue
        for u in graft(t[i]): yield tuple(sorted(t[:i]+(u,)+t[i+1:]))
size={};gam={};val={}
def info(t):
    if t in size: return
    n=1;g=1
    for u in t: info(u); n+=size[u]; g*=gam[u]
    size[t]=n; gam[t]=g*n
def phi(t):      # entries of A * (product over the branches)
    if t not in val: x=prod(t); val[t]=[mp.fsum(v*x[j-1] for j,v in r) for r in R]
    return val[t]
def prod(t):
    x=[mpf(1)]*s
    for u in t: y=phi(u); x=[p*q for p,q in zip(x,y)]
    return x
L={()}; tot=0; print('stages',s,'digits',mp.dps,'max|a|',mp.nstr(max(abs(v) for v in a.values()),6),'max|b|',mp.nstr(max(map(abs,b)),6))
for n in range(1,N+1):
    if n>1: L={u for t in L for u in graft(t)}
    m=mpf(0)
    for t in L:
        info(t); assert size[t]==n; x=prod(t) ; m=max(m,abs(mp.fsum(p*q for p,q in zip(b,x))-mpf(1)/gam[t]))
    tot+=len(L); print('order',n,'trees',len(L),'total',tot,'max residual',mp.nstr(m,3),flush=True)
