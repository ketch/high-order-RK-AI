"""Exact elimination for the equations of fwd2.py. J^2 w(x1)=0 is linear in s. python3 fwd3.py K"""
import sympy as sp, sys
K=int(sys.argv[1]); Q={5:6,6:6,7:8,8:10}[K]; t,X,Y,s=sp.symbols('t X Y s')
j=K-2; A=sp.Matrix([[1]+[0]*j,[1]*(j+1)]+[[sp.Rational(1,k+i+1) for k in range(j+1)] for i in range(Q-j)]); q=A.nullspace(); assert len(q)==1
q=sp.Poly(sum(c*t**i for i,c in enumerate(q[0])),t); q=q*sp.ilcm(*[c.q for c in q.all_coeffs()]); print("q =",sp.factor(q.as_expr()))
J=lambda f:sp.Poly(f,t).integrate(t)
w=sp.Poly((t-s)*q.as_expr(),t,s); g=sp.Poly(sp.integrate(sp.expand(sp.integrate(sp.expand((t-s)*q.as_expr()),t)),t).subs(t,X),s); s1=sp.factor(-g.coeff_monomial(1)/g.coeff_monomial(s)); print("s =",s1)
num,den=sp.fraction(sp.cancel(s1)); ts=den*t-num       # den*(t-s)
a=sp.integrate(q.as_expr(),t); vec=[ts*q.as_expr(),sp.integrate(a,t),ts*a,ts**2*q.as_expr()]
vec=[sp.Poly(sp.expand(v),t) for v in vec]; I=[v.integrate(t) for v in vec]
c1=[sp.factor(i.as_expr().subs(t,X)) for i in I]; c2=[sp.factor(v.as_expr().subs(t,X)) for v in vec]; cY=[sp.factor(i.as_expr().subs(t,Y)) for i in I]
def strip(e):
    e=sp.factor_list(sp.cancel(e))[1]; r=1
    for f,m in e:
        if sp.expand(f-X) ==0 or sp.expand(f-(X-1))==0 or sp.expand(f-Y)==0 or sp.expand(f-(Y-1))==0 or sp.expand(f-(X-Y))==0 or sp.expand(f+(X-Y))==0: continue
        r*=f
    return r
def d3(i,j,k): return sp.Matrix([[c[l] for l in (i,j,k)] for c in (c1,c2,cY)]).det(method='berkowitz')
D1=strip(sp.expand(d3(0,1,2))); D2=strip(sp.expand(d3(0,1,3))); D3=strip(sp.expand(d3(0,2,3)))
print("degrees",[(sp.Poly(D,X,Y).degree(X),sp.Poly(D,X,Y).degree(Y)) for D in (D1,D2,D3)])
R=sp.resultant(sp.Poly(D1,Y),sp.Poly(D2,Y)); fl=sp.factor_list(R)[1]
for f,m in fl:
    P=sp.Poly(f,X); 
    for x in P.nroots(n=20,maxsteps=500):
        ys=[y for y in sp.Poly(D1.subs(X,x),Y).nroots(n=20,maxsteps=500) if abs(D2.subs({X:x,Y:y}).evalf(20))<1e-9 and abs(D3.subs({X:x,Y:y}).evalf(20))<1e-9]
        if ys: print("factor degree",P.degree(),"mult",m,"x1",sp.N(x,10),"x2",[sp.N(y,10) for y in ys],"s",sp.N(s1.subs(X,x),10))
