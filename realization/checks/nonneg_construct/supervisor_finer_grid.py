import numpy as np, sympy as sp, math
from scipy.optimize import linprog
# 1. lemma: random grids whose angular gaps (endpoints adjoined, not used as nodes) are <= 2/m carry positive rules of degree n=m-1; control with larger gaps
rng=np.random.default_rng(0)
def feas(th,n):
    t=np.sin(th/2)**2; V=np.array([np.polynomial.legendre.legval(2*t-1,np.eye(n+1)[k]) for k in range(n+1)]); r=np.zeros(n+1); r[0]=1
    return linprog(np.zeros(len(t)),A_eq=V,b_eq=r,bounds=(0,None),method='highs').status==0
for fac in (1.0,1.6,2.2):
    ok=tot=0
    for n in range(1,15):
        m=n+1
        for _ in range(30):
            g=[];s=0
            while s<math.pi: d=fac*2/m*rng.choice([1,1,1,rng.random()]); g.append(d); s+=d
            th=np.cumsum(g); th=th[th<math.pi]; ok+=feas(th,n); tot+=1
    print('gaps up to %.1f * 2/m: positive rule exists in %d of %d grids'%(fac,ok,tot))
# 2. new count
K=lambda m: math.ceil(math.log(math.sin(1/m))/math.log(math.cos(1/m)))
N=lambda p:1+sum(K(m) for m in range(2,p+1))
Kold=lambda m: math.ceil(math.log(math.sin(1/(2*m)))/math.log(math.cos(1/(4*m))))
for p in (3,4,5,10,20,100,1000): print('p',p,'new',N(p),'old',1+sum(Kold(m) for m in range(2,p+1)),'formula %.0f'%(2/3*p**3*math.log(p)-2/9*p**3))
print('max N/(2/3 p^3 log p) for 3<=p<=3000:',max((N(p)/(2/3*p**3*math.log(p)),p) for p in range(3,400)))
# 3. kernel K of B(f,g)=int f(1-t)g(t) on tP_6 x tP_5
t=sp.symbols('t'); Kt=t*(429*t**6-1287*t**5+1485*t**4-825*t**3+225*t**2-27*t+1)
print('degree of K',sp.degree(Kt,t),'B(K,t^j), j=1..7:',[sp.integrate(sp.expand(Kt.subs(t,1-t)*t**j),(t,0,1)) for j in range(1,8)])
