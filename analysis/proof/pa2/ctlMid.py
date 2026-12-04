import numpy as np, itertools, math, sys
sys.path.insert(0,'/Users/user/Research/Projects/2026_high_order_exact_RK/analysis/proof/check')
from check_red_rank import unpack
from numpy.polynomial import polynomial as Pn
A,b,c=unpack(np.load('sol_p8_s11_n1_cs1.0_k10.npy'),11); n=1
def Lf(f): return sum(co*math.factorial(a)/math.factorial(n+a+1) for a,co in enumerate(f))
def img(w):
    p=np.array([0.,1.])
    for zz in reversed(w): p=Pn.polyint(p) if zz=='A' else Pn.polymulx(p)
    return p
def wv(w,y):
    y=y.copy()
    for zz in reversed(w): y=A@y if zz=='A' else c*y
    return y
# two-kill u2 = x b + y A^T b + z C b vanishing at 10,11 (indices 9,10)
B3=np.array([b,A.T@b,c*b]).T; _,_,vt=np.linalg.svd(B3[9:11]); co=vt[-1]; u2=B3@co
# weight r_u = x w + y J*w + z t w, w=(1-t)^n/n!: as functional f -> co0 L(f) + co1 L(J f) + co2 L(t f)
ru=lambda f: co[0]*Lf(f)+co[1]*Lf(Pn.polyint(f))+co[2]*Lf(Pn.polymulx(f))
W2=[w for k in range(3) for w in itertools.product('AC',repeat=k)]
V=np.array([wv(w,c) for w in W2]).T; Hp=np.array([np.pad(img(w),(0,4-len(img(w)))) for w in W2]).T
_,sv,vt=np.linalg.svd(V[1:5]); y=vt[4:].T@np.ones(3); v1=V@y; h1=Hp@y
mx=0
for k in range(4):
  for w in itertools.product('AC',repeat=k):
    lhs=u2[5:9]@wv(w,v1)[5:9]; f=h1.copy()
    for zz in reversed(w): f=Pn.polyint(f) if zz=='A' else Pn.polymulx(f)
    mx=max(mx,abs(lhs-ru(f)))
print('u2 at 10,11:',u2[9:],' max middle residual',mx,' scale',np.abs(u2).max())
