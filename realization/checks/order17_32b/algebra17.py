"""algebra17.py [X]: identities used in order17_32/NOTES.md, with sympy."""
import sympy as sp
t, x, y, z, f, om, mu, ka, rh, b = sp.symbols('t x y z f om mu ka rh b'); a = sp.symbols('a1:6'); J = lambda p: sp.expand(sum(q*t**(m[0]+1)/(m[0]+1) for m, q in sp.Poly(sp.expand(p), t).terms())); Z = lambda p: sp.expand(p) == 0
v = sum(a[i]*t**(i+1) for i in range(5)); o, u = J(v), J(J(v)); G = (t-x)*(t-y); s = x+y
print('(3.1):', Z(t*u-J(J(t*v+2*o))), Z(t**2*u-J(J(t**2*v+4*t*o+2*u))), Z(J(G*v)-(G*o-(2*t-s)*u+2*J(u))))
# words in Lemma 1: every value is f1(G w1)+f1(J^2 w2) with w1, w2 in Q_2(v0)
Q2 = [v, t*v, t**2*v, o, t*o, u]; B = sp.expand(G*v); ok = []
for name, p in (('f1 B', B), ('f1 u', u), ('g1 B', J(B)), ('g1 u', J(u)), ('g2 B', (t-x)*B), ('g2 u', (t-x)*u), ('l2 B', (t-x)*J(B)), ('l2 u', (t-x)*J(u))):
    c = sp.symbols('c0:12'); p = sp.expand(p); vals = {a[0]: 3, a[1]: -2, a[2]: 7, a[3]: 5, a[4]: 11, x: sp.Rational(2, 3), y: sp.Rational(-5, 7)}                     # generic rational values (random choice)
    q = sp.Poly(sp.expand((p-sum(c[i]*G*w for i, w in enumerate(Q2))-sum(c[6+i]*J(J(w)) for i, w in enumerate(Q2))).subs(vals)), t).all_coeffs(); ok.append((name, sp.degree(p, t) <= 9, bool(sp.linsolve(q, c))))
print('Lemma 1, value is f1 of an element of G Q_2+J^2 Q_2, degree <= 9 (at one rational point):', ok)
# (R3) -> (U): CB = 2AB+ka Cu-b u-rh Au, B = nu+mu u, b = fz, f = ka-mu, om = 2mu-rh, as a relation of formal columns
CN, AN, CU, U, AU = sp.symbols('CN AN CU U AU'); print('(U):', sp.expand((CN+mu*CU)-(2*(AN+mu*AU)+ka*CU-b*U-rh*AU)-(CN-2*AN-(ka-mu)*(CU-z*U)-(2*mu-rh)*AU)).subs(b, (ka-mu)*z).expand() == 0)
S = [sp.Rational(1)]; q = sp.symbols('s1:9'); p = 1+sum(q[i]*t**(i+1) for i in range(8)); so = sp.solve([sp.integrate(sp.expand(p*t**(j+1)), (t, 0, 1)) for j in range(8)], q, dict=True); p = p.subs(so[0]); print('S of degree 8, orthogonal to P_7 for the weight t, with S(0) = 1 exists and is unique:', len(so) == 1, ' int t^a tS, a = 0..8:', [sp.integrate(sp.expand(p*t**(j+1)), (t, 0, 1)) for j in range(9)])
