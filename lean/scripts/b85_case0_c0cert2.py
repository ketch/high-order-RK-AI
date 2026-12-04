import sympy as sp
exec(open('c0cert.py').read().split('# Vieta')[0].replace("print(","(lambda *a: None)("))
T1 = (N+8)*(R*(c4+c6)-2*S)-12*R
T2 = (N+7)*(N+8)*(R*c4*c6-2*S*(c4+c6))-36*R
T3 = (N+6)*(N+7)*(N+8)*(-2*S*c4*c6)-24*R
for T,c in ((T1,(-(N+5)*(N+6),2*N+10,-1,6)),(T2,(-(N+6)*(N+7),2*N+11,-1,1)),(T3,(-(N+6)*(N+7),2*N+12,-1,1))):
    lhs = Q**2*c[3]*F*T
    rhs = c[0]*Q**2*Y9 + c[1]*Q*(Y2-P*Y9) - Q*Y10 + P*(Y2-P*Y9)
    print(ex(lhs-rhs)==0)
# QP
cubP = (N+6)*(N+7)*(N+8)*x**3 - 12*(N+7)*(N+6)*x**2 + 36*(N+6)*x - 24
betaQ = N**3*x**2 + 21*N**2*x**2 - 8*N**2*x + 146*N*x**2 - 96*N*x + 8*N + 336*x**2 - 280*x + 40
Y11 = 20*u(0) - (c4+c6)*4*u(1) + c4*c6*u(2)
E = sp.cancel(ex(Y11)/F)
print('E=',L(E))
h1 = (N+8)*(s1+x)-12
h2 = (N+7)*(N+8)*(s2+x*s1)-36
Es = ex(E.subs({c4:s1-c6}).subs({c6:0}))  # careful: need symmetric form
# better: express E via s1,s2 directly
Es = ex(20*u(0)/F - s1*4*u(1)/F + s2*u(2)/F)
goal = (1-x)*P + (2+N)*Q
T = ex(betaQ*goal - (2+N)*Es)
q2, r2 = sp.pdiv(T, h2, s2)
lc2 = sp.LC(sp.Poly(h2, s2)); e2 = sp.degree(T, s2) - 1 + 1
# pdiv: lc^(deg f - deg g + 1) * f = q*g + r
k2 = sp.degree(T,s2) - sp.degree(h2,s2) + 1
assert ex(lc2**k2*T - q2*h2 - r2)==0
q1, r1 = sp.pdiv(r2, h1, s1); lc1 = sp.LC(sp.Poly(h1,s1)); k1 = sp.degree(r2,s1)-sp.degree(h1,s1)+1
assert ex(lc1**k1*r2 - q1*h1 - r1)==0
qp, r0 = sp.pdiv(r1, cubP, x); lcp = sp.LC(sp.Poly(cubP,x)); kp = sp.degree(r1,x)-sp.degree(cubP,x)+1
assert ex(lcp**kp*r1 - qp*cubP - r0)==0
print('r0 =', sp.factor(r0), 'k2,k1,kp', k2,k1,kp)
# total: lcp^kp lc1^k1 lc2^k2 T = lcp^kp lc1^k1 q2 h2 + lcp^kp q1 h1 + qp cubP
K = lcp**kp*lc1**k1*lc2**k2
A2 = lcp**kp*lc1**k1*q2; A1 = lcp**kp*q1; Ap = qp
assert ex(K*T - A2*h2 - A1*h1 - Ap*cubP)==0
print('K =', sp.factor(K))
# simplify: try to remove common factor
g = sp.gcd_list([sp.factor(K), sp.factor(A2), sp.factor(A1), sp.factor(Ap)])
print('gcd', g)
sub = lambda e: ex(e.subs({s1:c4+c6, s2:c4*c6}))
print('QP: K*betaQ*goal = K*(2+N)*E + A2*h2 + A1*h1 + Ap*hp')
print('K:', L(sp.cancel(K/g)))
for nm,A in (('A2',A2),('A1',A1),('Ap',Ap)):
    print(nm, len(L(sub(sp.cancel(A/g)))), L(sub(sp.cancel(A/g))))
