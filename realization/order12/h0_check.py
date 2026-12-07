"""Exact checks for PROOF_H0.md (characteristic 0, sympy; about 10 s). Command: python3 h0_check.py
(1) end polynomial: <t L_6' r> = r(1) for deg r <= 5.
(2) Case A: the polynomial identities in j that decide the types A1, A2, A3, and the contradictions in A1, A2; the quadratic in A3.
(3) The last step: the formula for I(a,b), its 5-adic leading term, the unit ideal for {P(a), P(b), I(a,b)}, and the order-8 analogue."""
import sympy as sp
t,y,a,b,j,th,c7,x,c,B,q,D,k=sp.symbols('t y a b j th c7 x c B q D k'); R=sp.Rational
# (1)
L=sp.expand(sp.legendre(6,2*t-1)); dL=sp.diff(L,t)
for i in range(6): assert sp.integrate(sp.expand(t*dL*t**i),(t,0,1))==1
# (2) T_j (a j + b) = C c^j with T_j/T_{j-1} = j x/(j+2-th): identity in j (three values j = 2,3,4, degree <= 2)
aa,bb=sp.symbols('aa bb')
id_=[(j*x*(aa*j+bb)-c*(j+2-th)*(aa*(j-1)+bb)).subs(j,i) for i in (2,3,4)]
g=sp.groebner([sp.expand(e) for e in id_]+[sp.expand(x*c*aa*q-1)],q,x,bb,th,c,aa,order='lex')       # aa != 0
assert all(g.contains(e) for e in (x-c,bb-aa,th-1)),g
g=sp.groebner([sp.expand(e.subs(aa,0)) for e in id_]+[sp.expand(x*c*bb*q-1)],q,x,bb,th,c,order='lex')  # aa = 0
assert all(g.contains(e) for e in (x-c,th-2)),g
# span of c^k and c^k/(k+1), k=1,2,3: f_k c^k in the span iff the second difference of (k+1) f_k is 0
d2=lambda f: sp.simplify(f(1)*2-2*f(2)*3+f(3)*4)
assert d2(lambda k:R(1,(k+1)))==0 and d2(lambda k:R(1))==0
assert d2(lambda k:R(1,(k+1)*(k+2)))!=0                # A1: int_0^c (c-t) f
assert d2(lambda k:R(k))!=0                            # A2: f'(c)
rho=sp.symbols('rho')
e=sp.factor(d2(lambda k:rho**k/((k+1)*(k+2)*(k+3)))); assert sp.rem(sp.numer(e),2*rho**2-6*rho+5,rho)==0   # A3
assert sp.discriminant(2*rho**2-6*rho+5,rho)==-4; print('A3: second difference =',e)
# A3 continued: c_6 is determined and equals x (in units of c: x = rho)
c6=sp.symbols('c6')
e=d2(lambda k:rho**(k+1)/((k+2)*(k+3))-c6*rho**k/((k+1)*(k+2)))
g=sp.groebner([2*rho**2-6*rho+5,sp.expand(e)],c6,rho,order='lex'); assert g.contains(c6-rho); print('A3: c_6 = x')
# Cases B, C: the two recurrences for U force c_7 = x, th' = th-1 (U_2..U_5 != 0; U_5 = 1, others inverted)
U=sp.symbols('U1:6'); ths=sp.symbols('ths')
eq=[(k+1-th)*U[k-1]-k*x*U[k-2] for k in (2,3,4,5)]+[(k+1-ths)*U[k]-(k+1)*c7*U[k-1] for k in (1,2,3,4)]
eq=[sp.expand(z.subs(U[4],1)) for z in eq]+[sp.expand(U[1]*U[2]*U[3]*q-1)]
g=sp.groebner(eq,q,*U[:4],c7,ths,x,th,order='grevlex')
assert g.contains(c7-x) and g.contains(ths-th+1); print("B, C: c_7 = x and th' = th-1")
# Case C: w_k = x^k/((k+1)(k+2)) (x=1) and (k+1-th'')w_{k+1} = (k+1)c_6 w_k, k=1,2,3, force c_6 = x
w=[R(1,(k+1)*(k+2)) for k in range(6)]
assert sp.solve([(k+1-ths)*w[k+1]-(k+1)*c6*w[k] for k in (1,2,3)],[c6,ths],dict=True)==[{c6:1,ths:-2}]
# (3)
def last(qq,ell):
    P=sp.Poly(sp.diff(sp.legendre(qq,y),y),y).primitive()[1].as_expr()
    Q=sp.Poly(sp.cancel((P-P.subs(y,b))/(y-b)),y)                  # P/(y-b) if P(b)=0
    Phi=sp.integrate(sp.expand((y+1)*Q.as_expr()),y); I=sp.expand(Phi.subs(y,a)-Phi.subs(y,-1))
    lc=sp.Poly(P,y).LC(); lead=R(lc,ell)*(1+b)*(1+a**ell)
    v=lambda r: sp.multiplicity(ell,r.q)
    rest=sp.Poly(sp.expand(I-lead),a,b); assert all(v(z)==0 for z in rest.coeffs())      # the rest is ell-integral
    assert all(z%ell==0 for z in sp.Poly(P,y).all_coeffs()[1:]) and lc%ell                # P = lc y^ell modulo ell
    G=sp.groebner([P.subs(y,a),P.subs(y,b),I],a,b,order='grevlex'); assert G.exprs==[1]
    N=sp.resultant(sp.resultant(I,P.subs(y,a),a),P.subs(y,b),b)
    print('q =',qq,' P =',P,' I = (%s/%s)(1+b)(1+a^%s) + integral;'%(lc,ell,ell),' unit ideal; product over all pairs of roots:',sp.factorrat(sp.Rational(N)) )
    r=sp.Poly(P,y).nroots(n=15); print('   smallest |I| over pairs of roots',min(abs(I.subs({a:s,b:z})) for s in r for z in r))
last(6,5); last(4,3)
print('all assertions hold')
