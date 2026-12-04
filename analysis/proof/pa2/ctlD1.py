import numpy as np, itertools, math, sympy as sp, re
fn='/Users/user/Research/Projects/2026_high_order_exact_RK/search/solutions/s13_p9_hpproj_khashin_j1.txt'
s=13; A=np.zeros((s,s)); b=np.zeros(s)
for line in open(fn):
    p=line.split()
    if not p or p[0]=='#': continue
    if p[0]=='a': A[int(p[1])-1,int(p[2])-1]=float(p[3])
    if p[0]=='b': b[int(p[1])-1]=float(p[2])
c=A.sum(1); print('c13',c[-1])
from numpy.polynomial import polynomial as Pn
def img(w):
    q=np.array([0.,1.])
    for zz in reversed(w): q=Pn.polyint(q) if zz=='A' else Pn.polymulx(q)
    return q
def wv(w,y):
    y=y.copy()
    for zz in reversed(w): y=A@y if zz=='A' else c*y
    return y
W3=[w for k in range(4) for w in itertools.product('AC',repeat=k)]
V=np.array([wv(w,c) for w in W3]).T; Hp=np.array([np.pad(img(w),(0,5-len(img(w)))) for w in W3]).T
_,sv,vt=np.linalg.svd(V[1:8]); ns=vt[7:].T
y=ns@np.random.default_rng(1).normal(size=ns.shape[1]); v=V@y; hh=Hp@y; v=v/hh[4]; hh=hh/hh[4]
K=np.array([np.linalg.matrix_power(A,i)@v for i in range(5)]).T[8:]
Tm=np.linalg.solve(K,np.diag(c[8:])@K)
# word equations with n=0, L = ∫ f
L=lambda f: sum(co/(a+1) for a,co in enumerate(f))
ell=np.array([b@np.linalg.matrix_power(A,i)@v for i in range(5)])
print('ell vs L(J^i h):',max(abs(ell[i]-L(Pn.polyint(hh,i) if i else hh)) for i in range(5)))
N=np.diag(np.ones(4),-1); mx=0
for k in range(5):
  for w in itertools.product('AC',repeat=k):
    M=np.eye(5); f=hh.copy()
    for Z in reversed(w): M=(N if Z=='A' else Tm)@M; f=Pn.polyint(f) if Z=='A' else Pn.polymulx(f)
    mx=max(mx,abs((ell@M)[0]-L(f)))
print('max word residual',mx,' D(1) row on tail:',ell@N-ell@(np.eye(5)-Tm))
print('tail nodes c9..c13',c[8:],'H4',ell[4],'diag T',np.diag(Tm))
