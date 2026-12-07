"""Exact algebra for PROOF.md (order 13, 20 stages), over Q.   Run: python3 check_algebra.py   (about 1 s)
The polynomials (E1)-(E3) are computed from their definitions as integrals; then every number used in the 13-adic argument is checked, and, independently,
the three polynomials generate the unit ideal over Q (Groebner basis)."""
from sympy import *
t,x,y,u,S,q,al,be,tau=symbols('t x y u S q alpha beta tau')          # y = x' of PROOF.md
J=lambda f:integrate(expand(f),t)-integrate(expand(f),t).subs(t,0)
I=lambda f:expand(integrate(expand(f),(t,0,1)))
# Step 3: integrations by parts, with generic T and Sigma = sigma^3, G = theta^2 T
T=sum(Symbol(f'T{i}')*t**i for i in range(3)); sg=(1-t)*(t-y); th=t*(t-x); Sg=sg**3; G=th**2*T; H=diff(G,t); om=diff(Sg,t,2)
assert expand(J(H)-G)==0 and all(om.subs(t,r).expand()==0 for r in (1,y)) and H.subs(t,0)==0 and expand(H.subs(t,x))==0
W=sg**2*th**2*T
assert expand(I(om*J(J(H)))+I(3*W*diff(sg,t)))==0
assert expand(I(om*J(J(J(H))))-I(W*sg))==0
assert expand(I(om*t*J(J(H)))+I(W*(3*t*diff(sg,t)-sg)))==0
M=Matrix([[Poly(p,t).coeff_monomial(t**i) for i in range(3)] for p in (sg,diff(sg,t),expand(t*diff(sg,t)))])
assert factor(M.det()) in (factor((1-y)**2),factor(-(1-y)**2)); print('sigma, sigma\', t sigma\' have determinant',factor(M.det()))
Th=th**3; assert expand(I(om*J(J(J(J(diff(Th,t,2))))))-I(Sg*Th))==0
# the three equations, first in x, y, then in S=(al+be)^2, q=al*be with al=2x-1, be=2y-1
mom=[I(sg**2*th**2*t**i) for i in range(5)]
D=Matrix(3,3,lambda i,j:mom[i+j]).det(method='berkowitz')
N=I(Sg*Th)
Gm=Matrix(6,6,lambda i,j:Rational(1,(i+j+2)*(i+j+3)))              # Gram matrix of P_5 for the weight t(1-t)
k=(Matrix([[x**i for i in range(6)]])*Gm.inv()*Matrix([y**i for i in range(6)]))[0]
E1=143*S*q+39*S+429*q**3+143*q**2+39*q+5
E2=(2145*S**2*q+165*S**2-12870*S*q**3-10890*S*q**2-2970*S*q-150*S+14157*q**5+29205*q**4+21450*q**3+6690*q**2+825*q+25)
E3=(1573*S**3+14157*S**2*q**2-3146*S**2*q-935*S**2-70785*S*q**4-94380*S*q**3-28446*S*q**2-1980*S*q+55*S
    +155727*q**6+273702*q**5+200013*q**4+75108*q**3+14905*q**2+1430*q+75)
sub={S:(2*x+2*y-2)**2,q:(2*x-1)*(2*y-1)}
for name,f,E in (('N',N,E1),('k',k,E2),('D',D,E3)):
    P,Q=Poly(expand(f),x,y),Poly(expand(E.subs(sub)),x,y); r=P.LC()/Q.LC(); assert r!=0 and (P-r*Q).is_zero; print(name,'=',r,'* its polynomial in S, q')
# 13-adic argument
v=lambda c:multiplicity(13,abs(int(c)))
p1,p2,p3=(Poly(E,S,q) for E in (E1,E2,E3))
wt=lambda m:2*m[0]+m[1]                                             # weight of S^i q^j
assert all(v(c)>=1 for m,c in p1.terms() if m!=(0,0)) and v(5)==0
div=lambda p,w:all(v(c)>=1 for m,c in p.terms() if wt(m)==w)
part=lambda p,w:expand(sum(c*tau**m[0] for m,c in p.terms() if wt(m)==w))
assert max(wt(m) for m in p2.monoms())==5 and div(p2,5) and max(wt(m) for m in p3.monoms())==6 and div(p3,6) and div(p3,5)
assert v(165)==0 and set(m for m in p2.monoms() if m[0]==2)=={(2,0),(2,1)} and v(p2.coeff_monomial(S**2*q))==1
P2,P3=(Poly(part(p,4),tau,modulus=13).monic() for p in (p2,p3)); print('weight 4 mod 13:',P2.as_expr(),' and ',P3.as_expr()); assert gcd(P2,P3).degree()==0
assert Poly(part(p1,3),tau).as_expr()==143*tau+429
w5,w4,w6=part(p2,5).subs(tau,-3)/13,part(p2,4).subs(tau,-3),part(p3,6).subs(tau,-3)/13; print('at tau=-3:',w5,w4,w6); assert all(v(z)==0 for z in (w5,w4,w6))
# independent of the valuation: unit ideal, and the primes
assert groebner([E1,E2,E3],S,q,order='grevlex').exprs==[1]
S0=-(429*q**3+143*q**2+39*q+5)/(13*(11*q+3)); f,g=(Poly(numer(together(E.subs(S,S0))),q).primitive()[1] for E in (E2,E3))
R=resultant(f,g); print('deg',f.degree(),g.degree(),'resultant',factorint(abs(R))); assert R!=0
print('E1 at 11q+3=0:',E1.subs(q,Rational(-3,11)).expand(),' leading coefficients',factorint(f.LC()),factorint(g.LC()))
print('all assertions hold')
