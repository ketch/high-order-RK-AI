from al import *
import sympy as S
x,t,j,a,z,w,b=S.symbols('x t j a z w b')
K=(4*x**3-9*x**2+5*x+t)/(6*x*x-15*x+10)
F=inp(sys.argv[1])
def at(f):return S.cancel(evalp(f,K,x))
v=[0]+[at(f)for f in F[17:23]]
m=[0]+[S.factor(((v[i]-x**(i-1)*v[1])/t).cancel().subs(t,0)*x**(1-i)/v[1].subs(t,0))for i in range(1,7)]
q=[S.factor(i*(i-1)*a*m[i-2]+i*(1-2*i*a)*m[i-1]+((i+1)*i*a-i)*m[i])for i in range(3,7)]
r=[S.factor(q[i+2]-2*q[i+1]+q[i])for i in range(2)]

B=S.resultant(*[S.fraction(h)[0] for h in r],a)
l=S.symbols('l')
u=[S.factor(i*(m[i-1]-m[i]))for i in range(7)]
H=S.Matrix([[i,-1,u[i],2*i*(i-1)]for i in range(3,7)])
C=S.cancel(H.det(method='domain-ge')).as_numer_denom()[0]
for pol,group in [(B,(2*x**2-6*x+5)*(24*x**4-120*x**3+225*x**2-180*x+50)*(384*x**9-4416*x**8+22824*x**7-69552*x**6+137623*x**5-183240*x**4+164075*x**3-95250*x**2+32550*x-5000)),
 (C,96*x**8-1032*x**7+4860*x**6-13093*x**5+22050*x**4-23730*x**3+15900*x**2-6050*x+1000)]:
   h=S.Poly(group,x,modulus=p)
   f=S.Poly(pol,x,modulus=p)
   assert h.degree()==S.degree(group,x) and f.rem(h).is_zero and f.diff().gcd(h).degree()==0
   for t0 in r+m[1:]+[K.subs(t,0)]:
      assert S.Poly(S.fraction(t0)[1],x,modulus=p).gcd(h).degree()==0
   print('simple pure incidence',h.degree())
