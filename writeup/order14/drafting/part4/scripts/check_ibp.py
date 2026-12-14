import sympy as sp
t=sp.symbols('t')
K=t-27*t**2+225*t**3-825*t**4+1485*t**5-1287*t**6+429*t**7
def B(f,g): return sp.integrate(sp.expand(f*g.subs(t,1-t)),(t,0,1))
J=lambda f: sp.integrate(f,(t,0,t))
A=sp.symbols('a1:8'); Gs=sp.symbols('g1:8')
a=sum(A[i]*t**(i+1) for i in range(7)); g=sum(Gs[i]*t**(i+1) for i in range(7))
d=lambda f: sp.diff(f,t)
print(sp.expand(B(t*d(a),g)-(B(d(a),g)-B(a,t*d(g))-B(a,g))))
print(sp.expand(B(t*d(a),J(g))-B(a,(1-t)*g-J(g))))
print(sp.expand(B(d(a),g)-B(a,d(g))))
print(sp.expand(B(d(K),g)-d(g).subs(t,0)/56))
print(sp.expand(B(a,g)-B(g,a)))
# four-entry: for a,g with B(a,g)=0, B(D_l a, g)=0, B(a, D_m g)=0 => (1-l-m)H = -a'(0)g'(0)/56
l,m=sp.symbols('l m')
Dop=lambda om,h: sp.expand((t-om)*d(h)+om*d(h).subs(t,0)*d(K))
H=B(d(a),g)-d(a).subs(t,0)*d(g).subs(t,0)/56
e1=B(Dop(l,a),g); e2=B(a,Dop(m,g)); e0=B(a,g)
# check (1-l-m)H + a'(0)g'(0)/56 is a combination of e0,e1,e2
c0,c1,c2=sp.symbols('c0 c1 c2')
expr=sp.expand((1-l-m)*H+d(a).subs(t,0)*d(g).subs(t,0)/56 - (c0*e0+c1*e1+c2*e2))
eqs=sp.Poly(expr,*A,*Gs).coeffs()
print(sp.solve(eqs,[c0,c1,c2]))
