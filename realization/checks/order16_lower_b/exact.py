"""exact.py : exact computations over Q used in the notes, recomputed by other routes than in small_checks.py (sympy)."""
import sympy as sp
t,k,w,y=sp.symbols('t k w y'); J=lambda f: sp.expand(sp.integrate(sp.expand(f),(t,0,t)))
K=sp.Integer(0)+t-35*t**2+385*t**3-1925*t**4+5005*t**5-7007*t**6+5005*t**7-1430*t**8
print('K orthogonal (weight 1-t, t^0..t^6):',all(sp.integrate(sp.expand(K*(1-t)*t**j),(t,0,1))==0 for j in range(7)),'; K/(t P_7^(1,1)(2t-1)) constant:',sp.simplify(sp.expand(sp.jacobi(7,1,1,2*t-1)*t)/K).is_number)
print('resultant of K/t and JK/t^2 (not 0):',sp.resultant(sp.expand(K/t),sp.expand(J(K)/t**2),t)!=0,'; (JK)(0) has a double zero at 0 only:',sp.Poly(J(K),t).coeff_monomial(t**2)!=0)
Q2=lambda q:[sp.expand(x) for x in (q,t*q,t*t*q,J(q),t*J(q),J(J(q)))]
mat=lambda L,n:sp.Matrix([[sp.Poly(p,t).coeff_monomial(t**j) for j in range(1,n+1)] for p in L])
M=mat(Q2(t**2*(t-1)**2),6); print('opening I: rank Q_2(q) =',M.rank(),' column of t zero:',M[:,0].is_zero_matrix)
M=mat(Q2(t*(t-1)*(t-sp.Rational(1,2))*(t-k)),6); F=18*k**3-39*k**2+25*k-3; print('opening II: det =',sp.factor(M.det()),'; F irreducible over Q:',sp.Poly(F,k).is_irreducible)
# theta from the recurrence (j+1-th) a_j = xi a_(j-1): in the field Q(k), F(k) = 0, with the rows j = 5, 6; then test all rows
al=sp.CRootOf(F,0); 
def red(e): n,d=sp.fraction(sp.together(e)); di=sp.invert(sp.Poly(d,k),sp.Poly(F,k)) if d.has(k) else sp.Poly(1/d,k); return sp.rem(sp.Poly(n,k)*di,sp.Poly(F,k)).as_expr()
A=M[:,:]; piv=None
N=A.extract(list(range(5)),list(range(6)))
for r in range(6):
    B=A.copy(); B.row_del(r); co=[red((-1)**j*B.extract(list(range(5)),[c for c in range(6) if c!=j]).det()) for j in range(6)]
    if any(c!=0 for c in co): break
a=[red(co[j]/sp.factorial(j+1)) for j in range(6)]
det=red(a[4]*a[4]-a[5]*a[3]); th=red((6*a[4]*a[4]-7*a[5]*a[3])/det); xi=red((a[4]*7*a[5]-a[5]*6*a[4])/det)
print('cubic: all a_j != 0:',all(x!=0 for x in a),'; theta =',th,'; xi =',xi,'; all rows:',all(red((j+1-th)*a[j-1]-xi*a[j-2])==0 for j in range(2,7)),'; theta+1 != 0:',red(th+1)!=0,'; xi != 0:',xi!=0)
# identities of Section 7
v=sum(sp.Symbol('v%d'%i)*t**i for i in range(1,6)); G=(t-w)*(t-y); o=J(v); u=J(o)
print('J(Gv0) = G o0-(2t-w-y)u0+2 J u0:',sp.expand(J(G*v)-(G*o-(2*t-w-y)*u+2*J(u)))==0)
print('J Q_2(v0) in <o0,t o0,t^2 o0,u0,t u0,J u0>:',[sp.expand(x)==0 for x in (J(t*v)-t*o+u, J(t*t*v)-t*t*o+2*t*u-2*J(u), J(t*o)-t*u+J(u))])
