"""Independent check of case 0 (pp. 528-530) for the blueprint.  All Y's are (n+8)! times the
printed Y_m (moment layer verified in check1985_table.py)."""
import sympy as sp
from check1985_engine import n, fac_ratio as fr

P, Q, R, S, c4, c5, c6, c7, x, t = sp.symbols('P Q R S c4 c5 c6 c7 x t')


def u(j):
    return P * fr(8 - j) + Q * fr(7 - j)


def Fct(j):
    return fr(j)


Y = {}
Y[1] = u(0) * R + u(1) * S
Y[2] = (12 * u(0) * R + 6 * u(1) * S) - (c4 + c6) * (3 * u(1) * R + 2 * u(2) * S) + c4 * c6 * (u(2) * R + u(3) * S)
Y[3] = (3 * u(0) * R + 2 * u(1) * S) - c4 * (u(1) * R + u(2) * S)
Y[4] = (4 * u(0) * R + 3 * u(1) * S) - c6 * (u(1) * R + u(2) * S)
Y[5] = (15 * u(0) * R + 8 * u(1) * S) - c4 * (4 * u(1) * R + 3 * u(2) * S) - c7 * (3 * u(1) * R + 2 * u(2) * S) + c4 * c7 * (u(2) * R + u(3) * S)
Y[6] = (5 * u(0) * R + 4 * u(1) * S) - c7 * (u(1) * R + u(2) * S)
Y[7] = (20 * u(0) * R + 12 * u(1) * S) - (c5 + c7) * (4 * u(1) * R + 3 * u(2) * S) + c5 * c7 * (u(2) * R + u(3) * S)
Y[8] = (4 * u(0) * R + 3 * u(1) * S) - c5 * (u(1) * R + u(2) * S)
Y[9] = (12 * R * Fct(8) + 6 * S * Fct(7)) - (c4 + c6) * (3 * R * Fct(7) + 2 * S * Fct(6)) + c4 * c6 * (R * Fct(6) + S * Fct(5))
Y[10] = (12 * u(1) * R + 6 * u(2) * S) - (c4 + c6) * (3 * u(2) * R + 2 * u(3) * S) + c4 * c6 * (u(3) * R + u(4) * S)
Y[11] = 20 * u(0) - (c4 + c6) * 4 * u(1) + c4 * c6 * u(2)

ex = sp.expand
U = sp.symbols('u0:5')
# 1. (3.1)-(3.3) with M from p. 528
u0, u1, u2, u3 = [u(j) for j in range(4)]
M = sp.Matrix([[u0 * u1 * R * S, (u0 * u2 - u1 ** 2) * R * S],
               [u0 * u1 * R ** 2 + 2 * u0 * u2 * R * S + u1 * u2 * S ** 2,
                (u0 * u2 - u1 ** 2) * R ** 2 + (u0 * u3 - u1 * u2) * R * S + (u1 * u3 - u2 ** 2) * S ** 2]])


def bil(p, q):
    return ex((sp.Matrix([[1, p]]) * M * sp.Matrix([1, q]))[0])


print('(3.1):', ex(Y[1] * Y[2] - Y[3] * Y[4] - bil(c4, c6)) == 0)
print('(3.2):', ex(Y[1] * Y[5] - Y[3] * Y[6] - bil(c4, c7)) == 0)
print('(3.3):', ex(Y[1] * Y[7] - Y[6] * Y[8] - bil(c5, c7)) == 0)
d = u0 * u1 * u3 - 2 * u0 * u2 ** 2 + u1 ** 2 * u2
print('(3.4) det M = RS^2(u0R+u1S) d:', ex(M.det() - R * S ** 2 * (u0 * R + u1 * S) * d) == 0)
print('(3.5) (n+8)!^3 d = 2PQ^2 (n+8)!^2/((n+6)!(n+7)!):', ex(d - 2 * P * Q ** 2 * fr(6) * fr(7)) == 0)
# index identities X1X2=X3X4, X1X5=X3X6, X1X7=X6X8
B6, B7, a76, a65, a54, D4, D5, S5, s6D = sp.symbols('B6 B7 a76 a65 a54 D4 D5 S5 s6D')
X1 = B7 * a76 * a65 * a54 * D4; X2 = S5 * (c5 - c4) * (c5 - c6) * D5; X3 = B7 * a76 * a65 * (c5 - c4) * D5
X4 = S5 * (c5 - c6) * a54 * D4; X5 = B6 * (c6 - c7) * a65 * (c5 - c4) * D5; X6 = B6 * (c6 - c7) * a65 * a54 * D4
X7 = B6 * (c6 - c7) * (c6 - c5) * s6D; X8 = B7 * a76 * (c6 - c5) * s6D
print('X identities:', ex(X1 * X2 - X3 * X4) == 0, ex(X1 * X5 - X3 * X6) == 0, ex(X1 * X7 - X6 * X8) == 0)

# 3. c5=c4, c6=c7 from here.  Y2 = P*Y9 + Q*G1, Y10 = P*G1 + Q*G2
Y2 = sp.Poly(ex(Y[2]), P, Q); Y10 = sp.Poly(ex(Y[10]), P, Q)
cP2 = Y2.coeff_monomial(P); cQ2 = Y2.coeff_monomial(Q)
cP10 = Y10.coeff_monomial(P); cQ10 = Y10.coeff_monomial(Q)
print('Y2 linear in (P,Q):', Y2.total_degree() == 1 and Y2.coeff_monomial(1) == 0)
print('coef of P in Y2 == Y9:', ex(cP2 - Y[9]) == 0)
print('coef of P in Y10 == coef of Q in Y2 (G1):', ex(cP10 - cQ2) == 0)
G1, G2 = cQ2, cQ10
# 4. S = -x R/2; equations Y9, G1, G2 are (R/2)*rows of (3.12) times (1,-e1,e2,-e3)
e1 = c4 + c6 + x; e2 = c4 * c6 + c4 * x + c6 * x; e3 = c4 * c6 * x
vec = sp.Matrix([1, -e1, e2, -e3])
rows312 = sp.Matrix([[24 * fr(8 - k + 0) / 1 if False else 0 for k in range(4)] for _ in range(3)])
# (3.12) row r: 24/(8-r+n)!, 6/(7-r+n)!, 2/(6-r+n)!, 1/(5-r+n)!   times (n+8)!
M312 = sp.Matrix([[24 * fr(8 - r), 6 * fr(7 - r), 2 * fr(6 - r), fr(5 - r)] for r in range(3)])
for name, G, r in [('Y9', Y[9], 0), ('G1', G1, 1), ('G2', G2, 2)]:
    lhs = ex(G.subs(S, -x * R / 2))
    rhs = ex(R / 2 * (M312[r, :] * vec)[0])
    print(f'{name} = (R/2) * row {r} of (3.12) . (1,-e1,e2,-e3):', ex(lhs - rhs) == 0)
minor = sp.factor(M312[:, 1:].det())
print('minor of (3.12), cols 2-4, times (n+8)!^3 :', minor)
E1, E2, E3 = sp.symbols('E1 E2 E3')
sol = sp.solve(list(M312 * sp.Matrix([1, -E1, E2, -E3])), [E1, E2, E3], dict=True)[0]
print('e1,e2,e3 =', [sp.factor(sol[k]) for k in (E1, E2, E3)])
p = ex((n + 6) * (n + 7) * (n + 8) * (t ** 3 - sol[E1] * t ** 2 + sol[E2] * t - sol[E3]))
p = sp.expand(sp.cancel(p))
print('p(t) =', sp.factor(p), ' equals Butcher p:', ex(p - ((n + 8) * (n + 7) * (n + 6) * t ** 3 - 12 * (n + 7) * (n + 6) * t ** 2 + 36 * (n + 6) * t - 24)) == 0)
px = p.subs(t, x)

# 5. Y11 with c4+c6 = e1-x, c4c6 = e2 - x(e1-x)
s_, p_ = sp.symbols('s_ p_')
Y11 = ex(Y[11].subs({c4: s_, c6: 0}))  # placeholder not used
Y11 = ex(20 * u(0) - s_ * 4 * u(1) + p_ * u(2))
sE1 = sp.cancel(sol[E1]); sE2 = sp.cancel(sol[E2])
Y11x = sp.together(Y11.subs({s_: sE1 - x, p_: sE2 - x * (sE1 - x)}))
num = sp.expand(sp.numer(Y11x)); den = sp.denom(Y11x)
alpha = sp.Poly(num, P, Q).coeff_monomial(P); beta = sp.Poly(num, P, Q).coeff_monomial(Q)
r1 = sp.rem(ex(alpha * (2 + n) - beta * (1 - x)), px, x)
print('denominator of Y11 after substitution:', sp.factor(den))
print('alpha(2+n) - beta(1-x) == 0 mod p(x):', sp.simplify(r1) == 0)
resb = sp.factor(sp.resultant(px, beta, x))
print('Res_x(p, beta) =', resb)
print('beta =', sp.factor(beta))

# 6. Q = -(1-x)P/(2+n), S = -xR/2 in Y3, Y6 (c5=c4, c7=c6)
sub = {Q: -(1 - x) * P / (2 + n), S: -x * R / 2}
Y3 = sp.factor(sp.together(Y[3].subs(sub)))
Y6 = sp.factor(sp.together(Y[6].subs(sub).subs(c7, c6)))
print('Y3 =', Y3)
print('Y6 =', Y6)
# Y3 = k*(M4 - c4 L): extract as linear in c4
y3 = sp.Poly(sp.together(Y[3].subs(sub) * 2 * (2 + n) / (-P * R)).as_numer_denom()[0], c4)
print('Y3 * (-2(2+n)/(PR)) as poly in c4 (should be M4 - c4 L):')
k = -P * R / (2 * (2 + n))
L_ = 10 * fr(7) - 6 * x * fr(6) + x ** 2 * fr(5)
M4 = 36 * fr(8) - 16 * x * fr(7) + 2 * x ** 2 * fr(6)
M7 = 60 * fr(8) - 30 * x * fr(7) + 4 * x ** 2 * fr(6)
print('Y3 == k (M4 - c4 L):', sp.simplify(Y[3].subs(sub) - k * (M4 - c4 * L_)) == 0)
print('Y6 == k (M7 - c6 L):', sp.simplify(Y[6].subs(sub).subs(c7, c6) - k * (M7 - c6 * L_)) == 0)
e3v = sp.cancel(sol[E3])
quint = sp.cancel(e3v * L_ ** 2 - x * M4 * M7)
qnum = sp.factor(quint)
print('e3 L^2 - x M4 M7 =', qnum)
qB = (2 * (8 + n) ** 2 * (7 + n) ** 3 * (6 + n) * x ** 5 - (284 + 37 * n) * (8 + n) * (7 + n) ** 2 * (6 + n) * x ** 4
      + 6 * (321 + 43 * n) * (8 + n) * (7 + n) * (6 + n) * x ** 3 - 18 * (294 + 47 * n) * (8 + n) * (7 + n) * x ** 2
      + 180 * (50 + 7 * n) * (7 + n) * x - 600 * (8 + n))
ratio = sp.factor(sp.cancel(quint / qB))
print('ratio to Butcher quintic q(x) (printed p.530), scaled by (n+8)!^2:', ratio)
resq = sp.factor(sp.resultant(px, ex(qB), x))
print('Res_x(p, q) =', resq)
g = 17 * n ** 3 - 5 * n ** 2 - 680 * n - 1600
print('g at 0..10:', [g.subs(n, i) for i in range(11)])
m = sp.Symbol('m')
print('g(m+8) =', sp.expand(g.subs(n, m + 8)))
print('real roots of g:', [sp.N(r_, 6) for r_ in sp.real_roots(sp.Poly(g, n))])
