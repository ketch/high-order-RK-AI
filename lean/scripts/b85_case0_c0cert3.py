import sympy as sp
exec(open('c0cert.py').read().split('# Vieta')[0].replace("print(","(lambda *a: None)("))
T2 = (N+7)*(N+8)*(R*c4*c6-2*S*(c4+c6))-36*R
print(ex(Q**2*F*T2 - (-(N+5)*(N+7)*Q**2*Y9 + (2*N+11)*Q*(Y2-P*Y9) - Q*Y10 + P*(Y2-P*Y9)))==0)
def f(j): return sp.cancel(ifac(j)/F)
Y3 = sp.cancel(ex((3*u(0)*R+2*u(1)*S)-c4*(u(1)*R+u(2)*S))/F)
Y6 = sp.cancel(ex((5*u(0)*R+4*u(1)*S)-c6*(u(1)*R+u(2)*S))/F)
print('Y3/F=',L(Y3)); print('Y6/F=',L(Y6))
Lc = 10*f(7)-6*x*f(6)+x**2*f(5)
M4 = 36*f(8)-16*x*f(7)+2*x**2*f(6)
M7 = 60*f(8)-30*x*f(7)+4*x**2*f(6)
hS = x*R + 2*S
hQP = (1-x)*P + (2+N)*Q
for nm,Y,M,c in (('3',Y3,M4,c4),('6',Y6,M7,c6)):
    # target: P*R*(M - c*Lc) * K = lam*Y + a*hS + b*hQP
    T = ex(2*(2+N)*Y)
    qS, rS = sp.pdiv(T, hS, S); kS = sp.degree(T,S)  # lc=2
    assert ex(2**kS*T - qS*hS - rS)==0
    qQ, rQ = sp.pdiv(rS, hQP, Q); kQ = sp.degree(rS,Q)
    assert ex((2+N)**kQ*rS - qQ*hQP - rQ)==0
    ratio = sp.factor(sp.cancel(rQ/(P*R*(M-c*Lc))))
    print(nm, 'kS,kQ', kS,kQ, 'ratio', ratio)
    # (2+N)^kQ 2^kS T = (2+N)^kQ qS hS + qQ hQP + ratio*P*R*(M-cL)
    print(' cS', L((2+N)**kQ*qS)); print(' cQ', L(qQ))
quintQ = (2 * (8 + N) ** 2 * (7 + N) ** 3 * (6 + N) * x ** 5 - (284 + 37 * N) * (8 + N) * (7 + N) ** 2 * (6 + N) * x ** 4
           + 6 * (321 + 43 * N) * (8 + N) * (7 + N) * (6 + N) * x ** 3 - 18 * (294 + 47 * N) * (8 + N) * (7 + N) * x ** 2
           + 180 * (50 + 7 * N) * (7 + N) * x - 600 * (8 + N))
qL = N**6*0
d3 = (N+6)*(N+7)*(N+8)
lhs = 24*Lc**2 - d3*x*M4*M7
print('ratio quint', sp.factor(sp.cancel(lhs/quintQ)))
h3 = d3*c4*c6*x - 24
hM4 = M4 - c4*Lc; hM7 = M7 - c6*Lc
# lhs = -x*M7*d3*hM4 - d3*x*c4*Lc*hM7 - Lc^2*h3
print(ex(lhs - (-x*M7*d3*hM4 - d3*x*c4*Lc*hM7 - Lc**2*h3))==0)
print('Lc', L(Lc)); print('M4', L(M4)); print('M7', L(M7))
print('---lean')
for nm,Y,M,c in (('3',Y3,M4,c4),('6',Y6,M7,c6)):
    T = ex(2*(2+N)*Y)
    qS, rS = sp.pdiv(T, hS, S); qQ, rQ = sp.pdiv(rS, hQP, Q)
    cS = ex((2+N)*qS); cQ = ex(qQ)
    # 2(N+2) P R (M - c L) = cS hS + cQ hQP - 4(2+N) Y
    assert ex(2*(N+2)*P*R*(M-c*Lc) - cS*hS - cQ*hQP + 4*(2+N)*Y)==0
    print(nm,'cS', L(cS).replace('x','t')); print(nm,'cQ', L(cQ).replace('x','t'))
