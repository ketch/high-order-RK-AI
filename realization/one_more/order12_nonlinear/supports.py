"""Supports of the defect spaces of a stored method (lines 'a i j v', 'b i v'), all rooted trees.
Fn_k: span of forest columns with at most k vertices and polynomial 0.  hat-Fn_k: rows of degree <= k with weight 0
(generated from b by *A and by componentwise multiplication with forest columns).
usage: python3 supports.py FILE KMAX"""
import sys
from mpmath import mp, mpf
mp.dps=30
a={};b={}
for l in open(sys.argv[1]):
    if l[0]=='#': continue
    w=l.split()
    if w[0]=='a': a[int(w[1])-1,int(w[2])-1]=mpf(w[3])
    elif w[0]=='b': b[int(w[1])-1]=mpf(w[2])
n=max(b)+1; K=int(sys.argv[2])
A=[[a.get((i,j),mpf(0)) for j in range(n)] for i in range(n)]; b=[b.get(i,mpf(0)) for i in range(n)]
c=[mp.fsum(r) for r in A]
import numpy as np
A=np.array(A,dtype=object); b=np.array(b,dtype=object); c=np.array(c,dtype=object)
TOL=mpf(10)**-14
def echelon(V,rev=False):
    """reduced echelon form; pivots at first (or last, rev) possible stages"""
    V=[v.copy() for v in V]; out=[]; order=range(n-1,-1,-1) if rev else range(n)
    for s in order:
        if not V: break
        k=max(range(len(V)),key=lambda k:abs(V[k][s]))
        if abs(V[k][s])<TOL: continue
        p=V.pop(k); p=p/p[s]
        V=[v-v[s]*p for v in V]; out=[(t,v-v[s]*p) for t,v in out]+[(s,p)]
    return out
def red(V,rev=False): return [v/max(abs(x) for x in v) for v in V if max(abs(x) for x in v)>TOL]
one=np.array([mpf(1)]*n,dtype=object)
F={1:[]}; 
def q(k): return A.dot(c**(k-1))-c**k/mpf(k)
for k in range(2,K+1):
    gen=list(F[k-1])+[A.dot(v) for v in F[k-1]]+[q(k)]
    for j in range(1,k-1):      # F_{k-j} * E_j
        for v in F[k-j]:
            gen.append(v*c**j)
            if j in F: gen+= [v*w for w in F[j]]
    F[k]=[v for _,v in echelon(red(gen))]
def wq(k): return (b*c**(k-1)).dot(A)-b*(1-c**k)/mpf(k)
H={0:[],1:red([b.dot(A)-b*(1-c)])}
for k in range(2,K+1):
    gen=list(H[k-1])+[v.dot(A) for v in H[k-1]]+[wq(k)]
    for j in range(1,k): 
        for v in H[k-j]:
            gen.append(v*c**j)
            if j in F: gen+=[v*w for w in F[j]]
    for j in range(2,k+1):
        for w in F[j]: gen.append(b*c**(k-j)*w); gen+=[v*w for v in H[k-j]]
    H[k]=[v for _,v in echelon(red(gen),True)]
s=lambda x: '   .   ' if abs(x)<mpf(10)**-11 else '%7.3g'%float(x)
print('c ',' '.join(s(x) for x in c)); print('b ',' '.join(s(x) for x in b)); print('dims Fn',[len(F[k]) for k in range(1,K+1)],'hat',[len(H[k]) for k in range(1,K+1)])
for k in range(2,K+1):
    print('F',k); [print('  ',' '.join(s(x) for x in v)) for v in F[k]]
for k in range(1,K+1):
    print('H',k); [print('  ',' '.join(s(x) for x in v)) for v in H[k]]
for k in range(2,K+1): print('rank b*Fn_%d'%k,len(echelon(red([b*v for v in F[k]]))))
