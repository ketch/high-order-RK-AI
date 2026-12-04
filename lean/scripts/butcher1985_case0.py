"""Case 0 of Butcher (1985), Sec. 3 (pp. 528-530): symbolic-in-n checks and Bezout certificate.

Inputs are the Y-entries of Table 2.1 (checked in butcher1985_table.py) as polynomials in
P, Q, R, S, c4..c7, n (times F = 1/(n+8)!).  Run: python3 butcher1985_case0.py
"""
import sympy as sp
from butcher1985_engine import n, F, ifac, u
from butcher1985_table import ROWS

P, Q, R, S, x = sp.symbols('P Q R S x')
c4, c5, c6, c7 = sp.symbols('c4 c5 c6 c7')
f = ifac
U = lambda k: u(k, P, Q)


def Y(m):
    return sp.expand(ROWS[m][3](U, R, S, None, None))


def zero(e):
    return sp.simplify(sp.expand(e)) == 0


out = []


def say(*a):
    print(*a)


# (3.1)-(3.3)
u0, u1, u2, u3 = U(0), U(1), U(2), U(3)
M = sp.Matrix([[u0 * u1 * R * S, (u0 * u2 - u1 ** 2) * R * S],
               [u0 * u1 * R ** 2 + 2 * u0 * u2 * R * S + u1 * u2 * S ** 2,
                (u0 * u2 - u1 ** 2) * R ** 2 + (u0 * u3 - u1 * u2) * R * S + (u1 * u3 - u2 ** 2) * S ** 2]])
bil = lambda x1, x2: (sp.Matrix([[1, x1]]) * M * sp.Matrix([1, x2]))[0]
say('(3.1) Y1Y2 - Y3Y4 = [1 c4] M [1 c6]^T:', zero(Y(1) * Y(2) - Y(3) * Y(4) - bil(c4, c6)))
say('(3.2) Y1Y5 - Y3Y6 = [1 c4] M [1 c7]^T:', zero(Y(1) * Y(5) - Y(3) * Y(6) - bil(c4, c7)))
say('(3.3) Y1Y7 - Y6Y8 = [1 c5] M [1 c7]^T:', zero(Y(1) * Y(7) - Y(6) * Y(8) - bil(c5, c7)))
d = u0 * u1 * u3 - 2 * u0 * u2 ** 2 + u1 ** 2 * u2
say('(3.4) det M = R S^2 (u0R+u1S)(u0u1u3-2u0u2^2+u1^2u2):',
    zero(M.det() - R * S ** 2 * (u0 * R + u1 * S) * d))
say('(3.5) u0u1u3-2u0u2^2+u1^2u2 = 2 P Q^2/((6+n)!(7+n)!(8+n)!):', zero(d - 2 * P * Q ** 2 * f(6) * f(7) * f(8)))

# (3.8)-(3.11) with c5 = c4, c7 = c6 (X2 = X9 = X10 = X11 = 0)
sub = {c5: c4, c7: c6}
Y2, Y9, Y10, Y11 = [Y(m).subs(sub) for m in (2, 9, 10, 11)]
# Y2 = P*Y9 + Q*G1 ; Y10 = P*G1 + Q*G2  (G1, G2 independent of P, Q)
G1 = sp.expand((Y2 - P * Y9) / Q)
G2 = sp.expand((Y10 - P * G1) / Q)
say('Y2 - P*Y9 is divisible by Q, quotient free of P,Q:', not (G1.has(P) or G1.has(Q)))
say('Y10 - P*G1 is divisible by Q, quotient free of P,Q:', not (G2.has(P) or G2.has(Q)))
# with S = -x R/2 the three equations are R/2 * rows of (3.12)
e1, e2, e3 = c4 + c6 + x, c4 * c6 + x * (c4 + c6), c4 * c6 * x
row = lambda k: 24 * f(8 - k) - 6 * f(7 - k) * e1 + 2 * f(6 - k) * e2 - f(5 - k) * e3
for name, G, k in (('Y9', Y9, 0), ('G1', G1, 1), ('G2', G2, 2)):
    say(f'{name}|_(S=-xR/2) = (R/2) * row{k} of (3.12):', zero(G.subs(S, -x * R / 2) - R / 2 * row(k)))

# Solve (3.12) for (e1, e2, e3): the 3x3 minor of columns 2..4
Mx = sp.Matrix([[24 * f(8 - k), 6 * f(7 - k), 2 * f(6 - k), f(5 - k)] for k in range(3)]) / F
minor = sp.factor((Mx[:, 1:]).det())
say('3x3 minor (columns 2-4) of (3.12), times (n+8)!^3:', minor)
E1, E2, E3 = sp.symbols('E1 E2 E3')
sol = sp.solve([Mx[k, 0] - Mx[k, 1] * E1 + Mx[k, 2] * E2 - Mx[k, 3] * E3 for k in range(3)], [E1, E2, E3])
say('unique solution:', {k: sp.factor(v) for k, v in sol.items()})
pcoef = [(8 + n) * (7 + n) * (6 + n), -12 * (7 + n) * (6 + n), 36 * (6 + n), -24]
p = sum(cf * x ** (3 - i) for i, cf in enumerate(pcoef))
say('p(x) = (n+8)(n+7)(n+6) (x^3 - E1 x^2 + E2 x - E3):',
    zero(p - (8 + n) * (7 + n) * (6 + n) * (x ** 3 - sol[E1] * x ** 2 + sol[E2] * x - sol[E3])))

# Q/P from (3.11):  Y11 is linear in P, Q: alpha P + beta Q
Y11s = sp.expand(Y11 / F)
alpha, beta = Y11s.coeff(P), Y11s.coeff(Q)
# eliminate c4+c6 = E1 - x, c4 c6 = E3/x  -> use c4c6 = E2 - x(E1 - x) (no division by x)
s1, s2 = sol[E1] - x, sol[E2] - x * (sol[E1] - x)
sym = sp.Symbol('sig1'), sp.Symbol('sig2')
say('Y11/F = alpha P + beta Q with alpha = 20f8-4(c4+c6)f7+c4c6 f6, beta likewise shifted:',
    zero(alpha - (20 * f(8) - 4 * (c4 + c6) * f(7) + c4 * c6 * f(6)) / F),
    zero(beta - (20 * f(7) - 4 * (c4 + c6) * f(6) + c4 * c6 * f(5)) / F))
alpha_x = sp.expand((20 * f(8) - 4 * s1 * f(7) + s2 * f(6)) / F)
beta_x = sp.expand((20 * f(7) - 4 * s1 * f(6) + s2 * f(5)) / F)
say('alpha, beta free of c4 after elimination:', not alpha_x.has(c4), not beta_x.has(c4))
# claim: (2+n) Q + (1-x) P = 0, i.e. alpha*(2+n) - beta*(1-x) == 0 mod p(x)
rem = sp.rem(sp.expand(sp.together(alpha_x * (2 + n) - beta_x * (1 - x)) * (n + 8) * (n + 7) * (n + 6)), p, x)
say('alpha (2+n) - beta (1-x) mod p(x):', sp.simplify(rem))
say('beta(x) factored:', sp.factor(beta_x))
rb = sp.resultant(sp.numer(sp.together(beta_x)), p, x)
say('Res_x(beta, p) =', sp.factor(rb))

# ---- (3.6), (3.7) after Q = -(1-x) P/(2+n), S = -x R/2 ; divided by P R / (2(2+n))
qs = {Q: -(1 - x) * P / (2 + n), S: -x * R / 2}
Y3 = Y(3).subs(sub).subs(qs)           # Y3 = (3u0R+2u1S) - c4(u1R+u2S) = 0  (X3 = 0 as c5 = c4)
Y6 = Y(6).subs(sub).subs(qs)           # Y6 = (5u0R+4u1S) - c7(u1R+u2S) = 0, c7 = c6
Lc = 10 * f(7) - 6 * x * f(6) + x ** 2 * f(5)
M4 = 36 * f(8) - 16 * x * f(7) + 2 * x ** 2 * f(6)
M7 = 60 * f(8) - 30 * x * f(7) + 4 * x ** 2 * f(6)
k = -P * R / (2 * (2 + n))
say('Y3 = k (M4 - c4 Lc), k = -PR/(2(2+n)):', zero(Y3 - k * (M4 - c4 * Lc)))
say('Y6 = k (M7 - c6 Lc):', zero(Y6 - k * (M7 - c6 * Lc)))
# product: (c4 Lc)(c6 Lc) x = M4 M7 x and x c4 c6 = E3
quint_raw = sp.expand((sol[E3] * Lc ** 2 - x * M4 * M7) / F ** 2)
quint_B = (2 * (8 + n) ** 2 * (7 + n) ** 3 * (6 + n) * x ** 5 - (284 + 37 * n) * (8 + n) * (7 + n) ** 2 * (6 + n) * x ** 4
           + 6 * (321 + 43 * n) * (8 + n) * (7 + n) * (6 + n) * x ** 3 - 18 * (294 + 47 * n) * (8 + n) * (7 + n) * x ** 2
           + 180 * (50 + 7 * n) * (7 + n) * x - 600 * (8 + n))
ratio = sp.factor(sp.together(quint_raw / quint_B))
say('(E3 Lc^2 - x M4 M7)(n+8)!^2 / Butcher quintic =', ratio)
q = sp.Poly(quint_B, x)
pp = sp.Poly(p, x)
res = sp.factor(sp.resultant(quint_B, p, x))
say('Res_x(quintic, p) =', res)
# Bezout cofactors over Q[n]: U p + V q = res, deg_x U <= 4, deg_x V <= 2
s_, t_, g_ = sp.gcdex(sp.Poly(p, x, domain='QQ(n)'), sp.Poly(quint_B, x, domain='QQ(n)'))
say('gcd over Q(n):', g_)
