import sympy as sp
N,F,P,Q,R,S,c4,c6,x,s1,s2 = sp.symbols('N F P Q R S c4 c6 x s1 s2')
def ifac(j):  # 1/(n+j)! in terms of F = 1/(n+8)!
    e = F
    for i in range(j+1, 9): e *= (N+i)
    return e
def u(k): return P*ifac(8-k)+Q*ifac(7-k)
def L(e): return str(sp.expand(e)).replace('**','^')
ex = sp.expand
# rows (F-form)
Y2 = (12*u(0)*R+6*u(1)*S)-(c4+c6)*(3*u(1)*R+2*u(2)*S)+c4*c6*(u(2)*R+u(3)*S)
Y9 = (12*R*ifac(8)+6*S*ifac(7))-(c4+c6)*(3*R*ifac(7)+2*S*ifac(6))+c4*c6*(R*ifac(6)+S*ifac(5))
Y10 = (12*u(1)*R+6*u(2)*S)-(c4+c6)*(3*u(2)*R+2*u(3)*S)+c4*c6*(u(3)*R+u(4)*S)
G1 = sp.cancel((ex(Y2)-ex(P*Y9))/Q); G2 = sp.cancel((ex(Y10)-ex(P*G1))/Q)
assert not G1.has(P) and not G1.has(Q) and not G2.has(P) and not G2.has(Q)
print('G1 =', L(G1)); print('G2 =', L(G2))
# Vieta: targets
T1 = (N+8)*(R*(c4+c6)-2*S)-12*R
T2 = (N+7)*(N+8)*(R*c4*c6-2*S*(c4+c6))-36*R
T3 = (N+6)*(N+7)*(N+8)*(-2*S*c4*c6)-24*R
a0,a1,a2 = sp.symbols('a0 a1 a2')
for name,T in (('T1',T1),('T2',T2),('T3',T3)):
    expr = ex(T - a0*Y9 - a1*G1 - a2*G2)
    eqs = sp.Poly(expr, R,S,c4,c6).coeffs()
    sol = sp.solve(eqs,[a0,a1,a2],dict=True)[0]
    den = sp.lcm([sp.denom(sp.factor(v)) for v in sol.values()])
    print(name, 'den', sp.factor(den))
    cs = [sp.factor(ex(sol[a]*den)) for a in (a0,a1,a2)]
    assert ex(den*T - cs[0]*Y9 - cs[1]*G1 - cs[2]*G2) == 0
    print(name, 'coeffs', [L(c) for c in cs])
