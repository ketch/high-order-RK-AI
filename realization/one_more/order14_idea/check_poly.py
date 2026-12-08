"""Exact checks (sympy, rational arithmetic) of the polynomial facts used in NOTES.md, Sections 3 to 5."""
from sympy import symbols, Poly, integrate, Rational, resultant, gcd, Matrix, expand
t=symbols('t')
L=429*t**6-1287*t**5+1485*t**4-825*t**3+225*t**2-27*t+1
K=expand(t*L)
I01=lambda f: integrate(f,(t,0,1))
J=lambda f: expand(integrate(f,(t,0,t)))
mom=[I01(K*t**a) for a in range(8)]
print('<K t^a>, a=0..7:',mom,' (equal for a<=6, different for a=7:',len(set(mom[:7]))==1 and mom[7]!=mom[0],')')
P7=expand(8*J(K)-(t-1)*K)
print('degree of P7 = 8JK-(t-1)K:',Poly(P7,t).degree(),' P7(0) =',P7.subs(t,0),' P7(1) =',P7.subs(t,1),' = 8<K>:',P7.subs(t,1)==8*mom[0])
print('<P7 t^a>, a=0..6:',[I01(P7*t**a) for a in range(7)])
def dim(polys,deg):
    M=Matrix([[Poly(p,t).coeff_monomial(t**i) for i in range(deg+1)] for p in polys]); return M.rank()
P8=[expand((t-1)*K),J(K)]
P9=P8+[expand(t*p) for p in P8]+[J(p) for p in P8]
P10=P9+[expand(t*p) for p in P9]+[J(p) for p in P9]
print('dim P_8, P_9, P_10 (spans generated from (t-1)K, JK by t and J):',dim(P8,8),dim(P9,9),dim(P10,10),' maximal possible: 2 4 6')
# every P in these spans: P(0)=0 and orthogonal to polynomials of degree <= 13-k
print('orthogonality:',all(I01(p*t**a)==0 for p in P8 for a in range(6)),all(I01(p*t**a)==0 for p in P9 for a in range(5)),all(I01(p*t**a)==0 for p in P10 for a in range(4)))
# polynomials of P_9 that must vanish at every node of a stage with u = 0 under hypothesis (H6): P - P(1)/P7(1) * P7
Q=[expand(p-p.subs(t,1)/P7.subs(t,1)*P7) for p in P9]
g=0
for q in Q: g=gcd(g,q)
print('gcd of {P - P(1)/P7(1) P7 : P in P_9}:',Poly(g,t).factor_list())
print('gcd(L, JK):',gcd(L,J(K)),'  gcd(L, J^2 K):',gcd(L,J(J(K))))
print('X-type right end: Res(L(t),L(2t)) != 0:',resultant(L,L.subs(t,2*t),t)!=0,' L(2) =',L.subs(t,2),' L(1/2) =',L.subs(t,Rational(1,2)))
print('L symmetric, L(1-t) = L(t):',expand(L.subs(t,1-t)-L)==0,'  L orthogonal to degree <= 5 for the weight t(1-t):',all(I01(t*(1-t)*L*t**a)==0 for a in range(6)))
