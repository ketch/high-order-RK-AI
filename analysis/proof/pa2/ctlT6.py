import numpy as np, pickle, itertools, math, sympy as sp, sys
sys.path.insert(0,'/Users/user/Research/Projects/2026_high_order_exact_RK/analysis/proof/check')
from check_red_rank import unpack
A,b,c=unpack(np.load('sol_p8_s11_n1_cs1.0_k10.npy'),11); n=1
from numpy.polynomial import polynomial as Pn
def Lf(f): return sum(co*math.factorial(a)/math.factorial(n+a+1) for a,co in enumerate(f))
def img(w):
    p=np.array([0.,1.])
    for zz in reversed(w): p=Pn.polyint(p) if zz=='A' else Pn.polymulx(p)
    return p
def wv(w,y):
    y=y.copy()
    for zz in reversed(w): y=A@y if zz=='A' else c*y
    return y
# check normalization
print('spine resid', max(abs(b@wv(w,c)-Lf(img(w))) for k in range(7) for w in itertools.product('AC',repeat=k)), 'c11',c[-1])
W2=[w for k in range(3) for w in itertools.product('AC',repeat=k)]
V=np.array([wv(w,c) for w in W2]).T; Hp=np.array([np.pad(img(w),(0,4-len(img(w)))) for w in W2]).T
# combos with V[1:5]=0 (stages 2..5)
_,sv,vt=np.linalg.svd(V[1:5]); ns=vt[4:].T
print('sv',sv)
y=ns@np.random.default_rng(0).normal(size=ns.shape[1]); v1=V@y; h1=Hp@y
print('v1',np.round(v1,6),'h1',h1)
K=np.array([np.linalg.matrix_power(A,i)@v1 for i in range(6)]).T[5:]   # stages 6..11
Tm=np.linalg.solve(K,np.diag(c[5:])@K)
X5=b@np.linalg.matrix_power(A,5)@v1
vars_,eqs=pickle.load(open('T6_gen.pkl','rb'))
sub={}
for i in range(6):
    for j in range(i+1): sub[sp.Symbol('t%d%d'%(i,j))]=Tm[i,j]
sub[sp.Symbol('X5')]=X5; 
for k,gg in enumerate(sp.symbols('g1:4')): sub[gg]=h1[k+1]
print('h1 const term',h1[0])
vals=[float(e.subs(sub)) for e in eqs]; print('max |eq| at numerical point',max(map(abs,vals)), 'upper T entries',np.max(abs(np.triu(Tm,1))))
