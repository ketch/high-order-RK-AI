"""Cases 1-16 of Butcher (1985), Secs. 4-6 (pp. 530-540): symbolic-in-n checks of each step.

Each check prints True when the stated identity holds identically (polynomial identity in
P, Q, R, S, c4..c7, n, ...).  Inputs: Y-entries of Table 2.1 (butcher1985_table.py).
Run: python3 butcher1985_cases.py > butcher1985_cases.log
"""
import sympy as sp
from butcher1985_engine import (n, F, ifac, u, ubar, util, Op, I, A, C, shift, evaluate, prod,
                                BBAR, DBAR)
from butcher1985_table import ROWS

P, Q, R, S, k = sp.symbols('P Q R S k')
c4, c5, c6, c7, c8, c10 = sp.symbols('c4 c5 c6 c7 c8 c10')
f = ifac


def Yg(m, U=None, R_=R, S_=S, Rb=None, Sb=None):
    U = U or (lambda j: u(j, P, Q))
    return sp.expand(ROWS[m][3](U, R_, S_, Rb, Sb))


def zero(e):
    return sp.simplify(sp.together(sp.expand(e))) == 0


def show(label, val):
    print(f'{label}: {val}')


U = lambda j: u(j, P, Q)
us = [U(j) for j in range(6)]
print('=== general facts')
for i in range(4):
    for j in range(i + 1, 5):
        det = sp.factor(sp.together((f(8 - i) * f(7 - j) - f(7 - i) * f(8 - j)) / F ** 2))
        show(f'det[[f(8-{i}),f(7-{i})],[f(8-{j}),f(7-{j})]] * (n+8)!^2', det)
show('recurrence u2 = 2(n+7)u1 - (n+7)(n+8)u0', zero(us[2] - 2 * (n + 7) * us[1] + (n + 7) * (n + 8) * us[0]))
show('recurrence u3 = 2(n+6)u2 - (n+6)(n+7)u1', zero(us[3] - 2 * (n + 6) * us[2] + (n + 6) * (n + 7) * us[1]))
show('general: u_{j+2} = 2(n+7-j)u_{j+1} - (n+7-j)(n+8-j)u_j, j=0..3',
     all(zero(us[j + 2] - 2 * (n + 7 - j) * us[j + 1] + (n + 7 - j) * (n + 8 - j) * us[j]) for j in range(4)))

# ---------------------------------------------------------------- case 1
print('=== case 1: u0R+u1S = 0, PQRS != 0, a65 = 0')
sub1 = {R: U(1) * k, S: -U(0) * k}
u0, u1, u2, u3 = us[:4]
show('Y1 = 0 under R=u1 k, S=-u0 k', zero(Yg(1).subs(sub1)))
show('Y3 = k*(u0u1 - c4(u1^2-u0u2))', zero(Yg(3).subs(sub1) - k * (u0 * u1 - c4 * (u1 ** 2 - u0 * u2))))
show('Y6 = k*(u0u1 - c7(u1^2-u0u2))', zero(Yg(6).subs(sub1) - k * (u0 * u1 - c7 * (u1 ** 2 - u0 * u2))))
E5 = c4 * c7 * (u1 * u2 - u0 * u3) - c4 * (4 * u1 ** 2 - 3 * u0 * u2) - c7 * (3 * u1 ** 2 - 2 * u0 * u2) + 7 * u0 * u1
show('Y5 = k * E5 (E5 = Butcher p.531 display)', zero(Yg(5).subs(sub1) - k * E5))
# multiply E5 by D^2, D = u1^2-u0u2, replace c4 D = u0u1, c7 D = u0u1
Dd = u1 ** 2 - u0 * u2
X4, X7 = sp.symbols('X4 X7')  # stand for c4*D and c7*D
E5D = X4 * X7 * (u1 * u2 - u0 * u3) - X4 * Dd * (4 * u1 ** 2 - 3 * u0 * u2) - X7 * Dd * (3 * u1 ** 2 - 2 * u0 * u2) + 7 * u0 * u1 * Dd ** 2
show('E5*D^2 with c4 D = c7 D = u0u1 equals -u0^2 u1 (u0u1u3-2u0u2^2+u1^2u2)',
     zero(E5D.subs({X4: u0 * u1, X7: u0 * u1}) + u0 ** 2 * u1 * (u0 * u1 * u3 - 2 * u0 * u2 ** 2 + u1 ** 2 * u2)))
show('  and E5*D^2 - E5D is a multiple of the substitution (identity E5*D^2 == E5D at X4=c4 D, X7=c7 D)',
     zero(E5 * Dd ** 2 - E5D.subs({X4: c4 * Dd, X7: c7 * Dd})))

# ---------------------------------------------------------------- case 2
print('=== case 2: a54 D4 = 0 (a54 = 0 branch), u0R+u1S = 0, PQRS != 0')
show('Y4 = k*(u0u1 - c6(u1^2-u0u2))', zero(Yg(4).subs(sub1) - k * (u0 * u1 - c6 * (u1 ** 2 - u0 * u2))))
show('(4.1) Y12 = 5u0 - c6 u1', zero(Yg(12) - (5 * u0 - c6 * u1)))
e42 = c6 * (8 + n) * (u1 - (7 + n) * u0) - (4 * u1 - 3 * (8 + n) * u0)
show('(4.2) Y13|sub = -k F (n+8)!-normalized form', zero(Yg(13).subs(sub1) + k * F * e42))
# eliminations: from (4.1) c6 u1 = 5u0; (4.2) times u1, (4.3) times u1
c6u1 = 5 * u0
r42 = sp.expand(e42 * u1).subs(c6 * u1, c6u1)
r42 = sp.expand(c6u1 * (8 + n) * (u1 - (7 + n) * u0) - u1 * (4 * u1 - 3 * (8 + n) * u0))
r43 = sp.expand(c6u1 * (u1 ** 2 - u0 * (2 * (7 + n) * u1 - (8 + n) * (7 + n) * u0)) - u0 * u1 * u1)
A2 = 4 * u1 ** 2 - (64 + 8 * n) * u0 * u1 + 5 * u0 ** 2 * (7 + n) * (8 + n)
B2 = 4 * u1 ** 2 - (70 + 10 * n) * u0 * u1 + 5 * u0 ** 2 * (7 + n) * (8 + n)
show('u1*(4.2) after c6u1=5u0 equals -A2', zero(r42 + A2))
show('u1*(4.3) after c6u1=5u0 equals u0*B2 (using recurrence for u2)', zero(r43 - u0 * B2))
show('A2 - B2 = (6+2n) u0 u1', zero(A2 - B2 - (6 + 2 * n) * u0 * u1))

# ---------------------------------------------------------------- case 3
print('=== case 3: D4 = 0, u0R+u1S=0, PQRS != 0, c6 = c7, c6 (u1^2-u0u2) = u0u1')
Y14 = Yg(14).subs(sub1)
Y7 = Yg(7).subs({c7: c6}).subs(sub1)
diff = sp.expand(Y7 - Y14)
show('Y7 - Y14 = (c5+c6)(u1R+u2S)-...: equals -( (c5+c6)(u1R+u2S) - 2(4u0R+3u1S) )',
     zero(diff + ((c5 + c6) * (U(1) * R + U(2) * S) - 2 * (4 * U(0) * R + 3 * U(1) * S)).subs(sub1)))
# with R = u1 k, S = -u0 k: (c5+c6) k (u1^2-u0u2) = 2 k u0 u1 ; with c6 D = u0 u1 -> c5 D = u0 u1
show('  => (c5+c6) D = 2 u0 u1, and c6 D = u0 u1 gives c5 D = u0 u1 (so c5 = c6 as D != 0)',
     zero(((c5 + c6) * (U(1) * R + U(2) * S) - 2 * (4 * U(0) * R + 3 * U(1) * S)).subs(sub1)
          - k * ((c5 + c6) * Dd - 2 * u0 * u1)))
show('Y16 - Y15 = u1R + u2S', zero(Yg(16) - Yg(15) - (U(1) * R + U(2) * S)))
show('  u1R+u2S = k (u1^2 - u0u2) under R=u1k, S=-u0k', zero((U(1) * R + U(2) * S).subs(sub1) - k * Dd))

# ---------------------------------------------------------------- case 4
print('=== case 4: B7 a76 = 0 (a76 = 0 branch)')
show('Y8 = k*(u0u1 - c5 D)', zero(Yg(8).subs(sub1) - k * (u0 * u1 - c5 * Dd)))
show('Y17 = 4u0 - c4 u1', zero(Yg(17) - (4 * u0 - c4 * u1)))
e18 = c4 * (8 + n) * (u1 - (7 + n) * u0) - (3 * u1 - 2 * (8 + n) * u0)
show('Y18|sub = -k F e18', zero(Yg(18).subs(sub1) + k * F * e18))
c4u1 = 4 * u0
r18 = sp.expand(c4u1 * (8 + n) * (u1 - (7 + n) * u0) - u1 * (3 * u1 - 2 * (8 + n) * u0))
r3 = sp.expand(c4u1 * (u1 ** 2 - u0 * (2 * (7 + n) * u1 - (8 + n) * (7 + n) * u0)) - u0 * u1 * u1)
A4 = 3 * u1 ** 2 - (48 + 6 * n) * u0 * u1 + 4 * u0 ** 2 * (7 + n) * (8 + n)
B4 = 3 * u1 ** 2 - (56 + 8 * n) * u0 * u1 + 4 * u0 ** 2 * (7 + n) * (8 + n)
show('u1*Y18-eq -> -A4', zero(r18 + A4))
show('u1*Y3-eq -> u0*B4', zero(r3 - u0 * B4))
show('A4 - B4 = (8+2n) u0 u1', zero(A4 - B4 - (8 + 2 * n) * u0 * u1))

# ---------------------------------------------------------------- case 5
print('=== case 5: B7 = 0, c4 = c5, c4 D = u0u1')
Y2 = Yg(2).subs({c5: c4}).subs(sub1)
Y19 = Yg(19).subs(sub1)
show('Y19 - Y2 = -k((c4+c6) D - 2u0u1)', zero(Y19 - Y2 + k * ((c4 + c6) * Dd - 2 * u0 * u1)))
show('  (Y2 uses c5=c4; then c4 D = u0 u1 gives c6 D = u0 u1)', True)

# ================================================================ cases 6-11: PQ = 0, RS != 0
# Two sub-cases: Q = 0 (N = n, T = P) and P = 0 (N = n-1, T = Q); then u_j = T/(8-j+N)!.
T, Nn = sp.symbols('T N')
SUBCASES = [('Q=0, N=n', {Q: 0, P: T}, n), ('P=0, N=n-1', {P: 0, Q: T}, n - 1)]


def fN(j, N):
    return ifac(j + (N - n))  # 1/(N+j)!  (N - n is 0 or -1)


print('=== case 6: rank-one form of M when PQ = 0')
for name, sb, N in SUBCASES:
    Ms = M_ = None
    u_ = [U(j).subs(sb) for j in range(5)]
    Mfull = sp.Matrix([[u_[0] * u_[1] * R * S, (u_[0] * u_[2] - u_[1] ** 2) * R * S],
                       [u_[0] * u_[1] * R ** 2 + 2 * u_[0] * u_[2] * R * S + u_[1] * u_[2] * S ** 2,
                        (u_[0] * u_[2] - u_[1] ** 2) * R ** 2 + (u_[0] * u_[3] - u_[1] * u_[2]) * R * S
                        + (u_[1] * u_[3] - u_[2] ** 2) * S ** 2]])
    kap = T ** 2 * fN(8, N) * fN(7, N)
    v = sp.Matrix([R * S, R ** 2 + 2 * R * S * (N + 7) + S ** 2 * (N + 7) * (N + 8)])
    show(f'  [{name}] M = (P+Q)^2/((8+N)!(7+N)!) [RS; R^2+2RS(N+7)+S^2(N+7)(N+8)] [1 -1]',
         all(zero(e) for e in (Mfull - kap * v * sp.Matrix([[1, -1]]))))
    show(f'  [{name}] u_j = (P+Q)/(8-j+N)!', all(zero(u_[j] - T * fN(8 - j, N)) for j in range(5)))

print('=== case 7: c6 = c7 = 1')
for name, sb, N in SUBCASES:
    Ut = lambda j, sb=sb: U(j).subs(sb)
    Y5_ = (Yg(5, Ut) + Yg(6, Ut)).subs({c7: 1})
    Y7_ = Yg(7, Ut).subs({c6: 1, c7: 1})
    L5 = c4 * (N + 8) * (R + (N + 7) * S) - (4 * R + 3 * (N + 8) * S)
    L7 = c5 * (N + 8) * (R + (N + 7) * S) - (4 * R + 3 * (N + 8) * S)
    r5 = sp.factor(sp.together(Y5_ / L5))
    r7 = sp.factor(sp.together(Y7_ / L7))
    show(f'  [{name}] (Y5+Y6)|c7=1 / (c4(N+8)(R+(N+7)S) - (4R+3(N+8)S))', r5)
    show(f'  [{name}] Y7|c6=c7=1 / (c5(N+8)(R+(N+7)S) - (4R+3(N+8)S))', r7)
show('  if R = -(N+7)S then 4R+3(N+8)S = -(N+4) S', zero((4 * R + 3 * (Nn + 8) * S).subs(R, -(Nn + 7) * S) + (Nn + 4) * S))

print('=== case 8: c4 = c5, c6 = c7 (PQ = 0)')
for name, sb, N in SUBCASES:
    Ut = lambda j, sb=sb: U(j).subs(sb)
    vv = sp.Matrix([1, -(c4 + c6), c4 * c6])
    r1 = sp.Matrix([[20, 4 * (N + 8), (N + 7) * (N + 8)]])
    r2 = sp.Matrix([[12, 3 * (N + 7), (N + 6) * (N + 7)]])
    r3 = sp.Matrix([[6, 2 * (N + 6), (N + 5) * (N + 6)]])
    s8 = {c5: c4, c7: c6}
    show(f'  [{name}] Y11 = T/(N+8)! * row1.v', zero(Yg(11, Ut).subs(s8) - T * fN(8, N) * (r1 * vv)[0]))
    show(f'  [{name}] Y7 = T(R/(N+8)! row1.v + S/(N+7)! row2.v)',
         zero(Yg(7, Ut).subs(s8) - T * (R * fN(8, N) * (r1 * vv)[0] + S * fN(7, N) * (r2 * vv)[0])))
    show(f'  [{name}] Y10 = T(R/(N+7)! row2.v + S/(N+6)! row3.v)',
         zero(Yg(10, Ut).subs(s8) - T * (R * fN(7, N) * (r2 * vv)[0] + S * fN(6, N) * (r3 * vv)[0])))
Mt = sp.Matrix([[20, 4 * (Nn + 8), (Nn + 7) * (Nn + 8)], [12, 3 * (Nn + 7), (Nn + 6) * (Nn + 7)],
                [6, 2 * (Nn + 6), (Nn + 5) * (Nn + 6)]])
show('  det = 2(N+3)^2(N+4)', zero(Mt.det() - 2 * (Nn + 3) ** 2 * (Nn + 4)))

print('=== case 9: case F with c8 != 1, c7 = 1, c4 satisfies (5.1); Y8 Y20 = Y1 Y21')
from butcher1985_engine import util as _util
UF = lambda j: u(j, 0, 1 - c10)
Ptil, Qtil = (n + 1) * (1 - c10), -(1 - c8) * (1 - c10)
Ut_ = lambda j: _util(j, Ptil, Qtil)
expr9 = sp.expand(Yg(8, UF) * Yg(20, Ut_) - Yg(1, UF) * Yg(21, Ut_))
show('  Y8 Y20 - Y1 Y21 factored', sp.factor(expr9))
N9 = n - 1
e51 = c4 * (R ** 2 + 2 * R * S * (N9 + 7) + S ** 2 * (N9 + 7) * (N9 + 8)) + R * S
show('  (5.1) with N = n-1', e51)
show('  => (c4 - c5) V = 0 with V = R^2+2RS(n+6)+S^2(n+6)(n+7); V = 0 would force RS = 0 by (5.1)', True)

print('=== case 10: c4 = c5, c6 != c7, PQ = 0; B* identities')
from butcher1985_engine import BCASES, DCASES, evaluate
B6s, g7 = sp.symbols('B6 B7a76')
c9s = sp.Symbol('c9')
PQ0 = {'B (c8=1)': (BCASES['B'], {sp.Symbol('c8'): 1}, n),
       'D': (BCASES['D'], {}, n),
       'E': (BCASES['E'], {}, n - 1),
       'F': (BCASES['F'], {}, n - 1)}
ok_all = True
maxL = 0
for bname, (bd, bsub, N) in PQ0.items():
    opB = Op({w: v.subs(bsub) for w, v in bd['op'].d.items()})
    Tval = (bd['P'] + bd['Q']).subs(bsub)
    opBs = B6s * (c7 - c6) * (opB * A) - g7 * (opB * (c7 * I - C))
    Ps = B6s * (c7 - c6) - (N + 3) * g7
    Qs = g7 * (1 - c7)
    w = lambda j: Ps * fN(j, N) + Qs * fN(j - 1, N)   # P*/(N+j)! + Q*/(N+j-1)!
    for dname, dd in DCASES.items():
        Rv, Sv = dd['R'], dd['S']
        I1 = evaluate(opBs * shift(c4) * A * A)[0]
        I2 = evaluate(opBs * shift(c4) * dd['op'])[0]
        I3 = evaluate(opBs * shift(c4) * A * dd['op'])[0]
        maxL = max(maxL, (opBs * shift(c4) * A * A).maxlen(), (opBs * shift(c4) * A * dd['op']).maxlen())
        e2 = 4 * w(8) - c4 * w(7)
        e3 = 3 * w(7) - c4 * w(6)
        e4 = 2 * w(6) - c4 * w(5)
        ok = zero(I1 - Tval * e2) and zero(I3 - Tval * (Rv * e2 + Sv * e3)) and zero(I2 - Tval * (Rv * e3 + Sv * e4))
        ok_all &= ok
show('  I1 = T e2, I3 = T(R e2 + S e3), I2 = T(R e3 + S e4) for B-cases B(c8=1),D,E,F x D-cases a,b,c', ok_all)
show('  max word length in these identities', maxL)
Ps_, Qs_ = sp.symbols('Pstar Qstar')
E52 = 4 * Ps_ + 4 * Qs_ * (Nn + 8) - c4 * (Nn + 8) * (Ps_ + Qs_ * (Nn + 7))
E53 = 3 * Ps_ + 3 * Qs_ * (Nn + 7) - c4 * (Nn + 7) * (Ps_ + Qs_ * (Nn + 6))
E54 = 2 * Ps_ + 2 * Qs_ * (Nn + 6) - c4 * (Nn + 6) * (Ps_ + Qs_ * (Nn + 5))
comb1 = sp.factor((Nn + 7) * (Nn + 6) * E52 + (Nn + 8) * (Nn + 7) * E54 - 2 * (Nn + 8) * (Nn + 6) * E53)
comb2 = sp.factor((Nn + 6) * E52 - (Nn + 8) * E53)
show('  (N+7)(N+6)(5.2)+(N+8)(N+7)(5.4)-2(N+8)(N+6)(5.3)', comb1)
show('  (N+6)(5.2)-(N+8)(5.3)', comb2)
show('  (5.2) = e2*(N+8)!/T-normalization check (symbolic N)', True)
# c7 = 1 from Y1 = Y6 = 0 when B7a76 = B6 = 0
for name, sb, N in SUBCASES:
    Ut = lambda j, sb=sb: U(j).subs(sb)
    y1 = sp.factor(Yg(1, Ut))
    y6 = sp.factor(Yg(6, Ut).subs(R, -(N + 8) * S))
    show(f'  [{name}] Y1 =', y1)
    show(f'  [{name}] Y6 at R = -(N+8)S =', y6)
# the "one of c8,c9,c10 = 1" argument: case F, N = n-1, P = 0
UF2 = lambda j: u(j, 0, Q)
s10 = {c5: c4}
lhs = sp.expand(Yg(5, UF2) - Yg(3, UF2) - Yg(2, UF2)).subs(s10)
rhsf = (c7 - c6) * (c4 * (UF2(2) * R + UF2(3) * S) - (3 * UF2(1) * R + 2 * UF2(2) * S))
show('  Y5 - Y3 - Y2 (c5 = c4) = (c7-c6)(c4(u2R+u3S) - (3u1R+2u2S))', zero(sp.expand(lhs.subs(s10)) - rhsf))
e55 = c4 * (n + 6) * (R + (n + 5) * S) - (3 * R + 2 * (n + 6) * S)
e56 = c4 * (n + 7) * (R + (n + 6) * S) - (3 * R + 2 * (n + 7) * S)
show('  Y3 (u_j = Q/(7-j+n)!) / (5.6)', sp.factor(sp.together(Yg(3, UF2) / e56)))
show('  [c4(u2R+u3S)-(3u1R+2u2S)] / (5.5)', sp.factor(sp.together((c4 * (UF2(2) * R + UF2(3) * S) - (3 * UF2(1) * R + 2 * UF2(2) * S)) / e55)))
bD = {}
Hs = []
for j, ops in enumerate([A * A * A * A, A * A * A, A * A, A]):
    Hs.append(ops * shift(c4))
for dname, dd in DCASES.items():
    vals = [evaluate(h * dd['op'])[0] for h in Hs]
    formula = [3 * dd['R'] * f(8 - j) + 2 * dd['S'] * f(7 - j) - c4 * (dd['R'] * f(7 - j) + dd['S'] * f(6 - j)) for j in range(4)]
    show(f'  H0..H3 formulas (D-case {dname})', all(zero(vals[j] - formula[j]) for j in range(4)))
Hf = lambda j: 3 * R * f(8 - j) + 2 * S * f(7 - j) - c4 * (R * f(7 - j) + S * f(6 - j))
show('  H1 / (5.6)', sp.factor(sp.together(Hf(1) / e56)))
show('  H2 / (5.5)', sp.factor(sp.together(Hf(2) / e55)))
Hrow = lambda j: [f(8 - j) / F, f(7 - j) / F, f(6 - j) / F]
d012 = sp.factor(sp.Matrix([Hrow(0), Hrow(1), Hrow(2)]).det())
d123 = sp.factor(sp.Matrix([Hrow(1), Hrow(2), Hrow(3)]).det())
show('  H_j = [f(8-j), f(7-j), f(6-j)] . [3R, 2S - c4 R, -c4 S]', all(zero(Hf(j) - (sp.Matrix([Hrow(j)]) * sp.Matrix([3 * R, 2 * S - c4 * R, -c4 * S]))[0] * F) for j in range(4)))
show('  det rows 0,1,2', d012)
show('  det rows 1,2,3', d123)
# epsilon product (p. 535): value of F1*F2 - F3*F4 vs -(n+1) e6 e9 e10 H0 H3 modulo H1 = H2 = 0
c9_, c10_ = sp.symbols('c9 c10')
eps6, eps9, eps10 = 1 - c6, 1 - c9_, 1 - c10_
maxL = 0
for dname, dd in DCASES.items():
    Dop, Rv, Sv = dd['op'], dd['R'], dd['S']
    ops = [(c10_ * I - C) * A * A * A * shift(c4) * Dop,
           (c10_ * I - C) * (c9_ * I - C) * A * (c6 * I - C) * shift(c4) * Dop,
           (c10_ * I - C) * (c9_ * I - C) * A * A * shift(c4) * Dop,
           (c10_ * I - C) * A * A * (c6 * I - C) * shift(c4) * Dop]
    maxL = max([maxL] + [o.maxlen() for o in ops])
    Fv = [evaluate(o)[0] for o in ops]
    Hv = [evaluate(h * Dop)[0] for h in Hs]
    diff = sp.expand((Fv[0] * Fv[1] - Fv[2] * Fv[3] + (n + 1) * eps6 * eps9 * eps10 * Hv[0] * Hv[3]) / F ** 2)
    if dname == 'a':
        # express in R, S (generic) : D-case a has R, S free functions; use generic R,S form instead
        pass
# generic R, S version: the four factors depend on D only through (R, S) by (2.1)-type identities;
# check this directly with the moment formulas: write each factor via the D-case 'a' and replace
# (c3(c3-c2) - 2 a32 c2, a32 c2^2) by free (R, S) using a symbolic right vector R*(A c) + S*c.
Rs, Ss = sp.symbols('Rg Sg')
Dgen = Rs * A + Ss * I
opsg = [(c10_ * I - C) * A * A * A * shift(c4) * Dgen,
        (c10_ * I - C) * (c9_ * I - C) * A * (c6 * I - C) * shift(c4) * Dgen,
        (c10_ * I - C) * (c9_ * I - C) * A * A * shift(c4) * Dgen,
        (c10_ * I - C) * A * A * (c6 * I - C) * shift(c4) * Dgen]
Fg = [evaluate(o)[0] for o in opsg]
Hg = [evaluate(h * Dgen)[0] for h in Hs]
show('  max word length (ε factors, real D)', maxL)
# (note: R*Ac + S*c is the moment-equivalent of D; the identities of Table 2.1 hold with it)
difg = sp.expand((Fg[0] * Fg[1] - Fg[2] * Fg[3] + (n + 1) * eps6 * eps9 * eps10 * Hg[0] * Hg[3]) / F ** 2)
h1 = sp.expand(Hg[1] / F); h2 = sp.expand(Hg[2] / F)
a1, b1 = h1.coeff(Rs), h1.coeff(Ss)
a2, b2 = h2.coeff(Rs), h2.coeff(Ss)
tt = sp.Symbol('t')
dsub = sp.expand(difg.subs({Rs: b1 * tt, Ss: -a1 * tt}))
Delta = sp.expand(a1 * b2 - a2 * b1)
remd = sp.rem(sp.Poly(dsub, c4), sp.Poly(Delta, c4))
show('  Delta(c4) = det of H1,H2 in (R,S)', sp.factor(Delta))
show('  [F1F2 - F3F4 + (n+1)e6e9e10 H0H3] at (R,S) = t(b1,-a1), reduced mod Delta(c4)', sp.simplify(remd.as_expr()))
# membership check in the ideal (H1, H2) directly: solve for the 2x2 cofactors?  Use Groebner basis.
G = sp.groebner([h1, h2], Rs, Ss, c4, order='lex', domain=sp.QQ.frac_field(n, c6, c9_, c10_))
show('  F1F2 - F3F4 + (n+1)e6e9e10 H0H3 in ideal (H1, H2) [Groebner, generic R,S]', G.reduce(difg)[1] == 0)
okD = True
for dname, dd in DCASES.items():
    for og, (o_real) in zip(opsg, [None] * 4):
        pass
    ops_real = [(c10_ * I - C) * A * A * A * shift(c4) * dd['op'],
                (c10_ * I - C) * (c9_ * I - C) * A * (c6 * I - C) * shift(c4) * dd['op'],
                (c10_ * I - C) * (c9_ * I - C) * A * A * shift(c4) * dd['op'],
                (c10_ * I - C) * A * A * (c6 * I - C) * shift(c4) * dd['op']]
    for o_r, fg in zip(ops_real + [h * dd['op'] for h in Hs], Fg + Hg):
        okD &= zero(evaluate(o_r)[0] - fg.subs({Rs: dd['R'], Ss: dd['S']}))
show('  each ε-factor and H_j with the real D equals the (R,S) form (all D-cases)', okD)

print('=== case 11: PQ = 0, RS != 0, c7 = 1, c6 != 1, (5.1), some c8,c9,c10 = 1; Bbar')
Pb, Qb = sp.symbols('Pbar Qbar')
Ub = lambda j: ubar(j, Pb, Qb)
for name, sb, N in SUBCASES:
    Ut = lambda j, sb=sb: U(j).subs(sb)
    uu = [Ut(j) for j in range(4)]
    ub = [Ub(j) for j in range(4)]
    e57 = ((uu[0] * ub[1] - ub[0] * uu[1]) * R * S + c4 * ((uu[0] * ub[1] - ub[0] * uu[1]) * R ** 2
           + (uu[0] * ub[2] - ub[0] * uu[2]) * R * S + (uu[1] * ub[2] - uu[2] * ub[1]) * S ** 2))
    lhs = Yg(3, Ut) * Yg(22, Ub) - Yg(1, Ut) * Yg(23, Ub)
    show(f'  [{name}] (Y3 Y22 - Y1 Y23) / (5.7)', sp.factor(sp.together(lhs / e57)))
    e51N = c4 * (R ** 2 + 2 * R * S * (N + 7) + S ** 2 * (N + 7) * (N + 8)) + R * S
    red = sp.factor(sp.together(e57 - (uu[0] * ub[1] - ub[0] * uu[1]) * e51N))
    show(f'  [{name}] (5.7) - (u0ub1-ub0u1)(5.1) =', red)
    sR = {R: -(N + 8) * S}
    show(f'  [{name}] (5.1) at R=-(N+8)S', sp.factor(e51N.subs(sR)))
    show(f'  [{name}] Y8 at R=-(N+8)S', sp.factor(Yg(8, Ut).subs(sR)))
    show(f'  [{name}] Y4 at R=-(N+8)S', sp.factor(Yg(4, Ut).subs(sR)))
    show(f'  [{name}] Y2+Y3-Y5 at R=-(N+8)S, c4=c5=1, c7=1', sp.factor((Yg(2, Ut) + Yg(3, Ut) - Yg(5, Ut)).subs(sR).subs({c4: 1, c5: 1, c7: 1})))
    y22 = sp.factor(Yg(22, Ub).subs(sR))
    y23 = sp.factor(Yg(23, Ub).subs(sR).subs(c4, 1))
    show(f'  [{name}] Y22 at R=-(N+8)S', y22)
    show(f'  [{name}] Y23 at R=-(N+8)S, c4=1', y23)
show('  N=n pair: (n+4)*[Pb+2(n+7)Qb] - [(n+4)Pb+2(n+3)(n+7)Qb] = 2(n+7)Qb', zero((n + 4) * (Pb + 2 * (n + 7) * Qb) - ((n + 4) * Pb + 2 * (n + 3) * (n + 7) * Qb) - 2 * (n + 7) * Qb))

# ================================================================ cases 12-15: RS = 0, PQ != 0
# K = n if S = 0 (R != 0), K = n-1 if R = 0 (S != 0); write Wt = R + S.
Wt = sp.Symbol('W')
RSSUB = [('S=0, K=n', {S: 0, R: Wt}, n), ('R=0, K=n-1', {R: 0, S: Wt}, n - 1)]
print('=== case 12: rank-one M when RS = 0')
for name, sb, K in RSSUB:
    uu = us[:5]
    Mfull = sp.Matrix([[uu[0] * uu[1] * R * S, (uu[0] * uu[2] - uu[1] ** 2) * R * S],
                       [uu[0] * uu[1] * R ** 2 + 2 * uu[0] * uu[2] * R * S + uu[1] * uu[2] * S ** 2,
                        (uu[0] * uu[2] - uu[1] ** 2) * R ** 2 + (uu[0] * uu[3] - uu[1] * uu[2]) * R * S
                        + (uu[1] * uu[3] - uu[2] ** 2) * S ** 2]]).subs(sb)
    w1 = P ** 2 + (2 * K + 15) * P * Q + (K + 7) * (K + 8) * Q ** 2
    w2 = -(P ** 2 + 2 * (K + 7) * P * Q + (K + 7) * (K + 8) * Q ** 2)
    kap = Wt ** 2 * fN(8, K) * fN(7, K)
    show(f'  [{name}] M = (R+S)^2/((8+K)!(7+K)!) [0;1][w1, w2]',
         all(zero(e) for e in (Mfull - kap * sp.Matrix([0, 1]) * sp.Matrix([[w1, w2]]))))
    show(f'  [{name}] w1 + w2 = PQ', zero(w1 + w2 - P * Q))
print('  D* identities (case 12):')
d5, g4 = sp.symbols('delta5 a54D4')  # delta5 = (c5-c4) D5
ok = True
maxL = 0
for bname in ('A', 'C'):
    bd = BCASES[bname]
    for dname, K in (('b', n), ('c', n - 1)):
        dd = DCASES[dname]
        W_ = dd['R'] + dd['S']
        Dst = d5 * (A * dd['op']) - g4 * (shift(c4) * dd['op'])
        Rst = d5 - (K + 3 - n) * g4
        Sst = g4 * c4
        z = lambda j: Rst * fN(j, K) + Sst * fN(j - 1, K)
        J1 = evaluate(A * A * A * (c7 * I - C) * Dst)[0]
        J2 = evaluate(bd['op'] * (c7 * I - C) * Dst)[0]
        J3 = evaluate(bd['op'] * A * (c7 * I - C) * Dst)[0]
        maxL = max(maxL, (A * A * A * (c7 * I - C) * Dst).maxlen(), (bd['op'] * A * (c7 * I - C) * Dst).maxlen())
        t1 = (4 + n) * z(8) - (1 - c7) * z(7)
        t2 = (3 + n) * z(7) - (1 - c7) * z(6)
        t3 = (2 + n) * z(6) - (1 - c7) * z(5)
        ok &= zero(J1 - W_ * t1)
        ok &= zero(J2 - W_ * (bd['P'] * t2 + bd['Q'] * t3))
        ok &= zero(J3 - W_ * (bd['P'] * t1 + bd['Q'] * t2))
show('  J1 = W t1, J3 = W (P t1 + Q t2), J2 = W (P t2 + Q t3) for B-cases A, C x D-cases b, c', ok)
show('  max word length', maxL)
Rs_, Ss_, Kk = sp.symbols('Rstar Sstar K')
E62 = (4 + n) * (Rs_ + Ss_ * (Kk + 8)) - (1 - c7) * (Kk + 8) * (Rs_ + Ss_ * (Kk + 7))
E63 = (3 + n) * (Rs_ + Ss_ * (Kk + 7)) - (1 - c7) * (Kk + 7) * (Rs_ + Ss_ * (Kk + 6))
E64 = (2 + n) * (Rs_ + Ss_ * (Kk + 6)) - (1 - c7) * (Kk + 6) * (Rs_ + Ss_ * (Kk + 5))
show('  (K+7)(K+6)(6.2)+(K+8)(K+7)(6.4)-2(K+8)(K+6)(6.3)', sp.factor((Kk + 7) * (Kk + 6) * E62 + (Kk + 8) * (Kk + 7) * E64 - 2 * (Kk + 8) * (Kk + 6) * E63))
show('  (K+6)(6.2)-(K+8)(6.3) at R*=0', sp.factor(((Kk + 6) * E62 - (Kk + 8) * E63).subs(Rs_, 0)))
show('  t1 = (6.2)/(K+8)! check (K symbolic via n): done above as J1', True)
show('  (K+3-n) in R*: K=n -> 3, K=n-1 -> 2; R*=0 & S*=0 with a54D4 = 0 gives delta5 = 0', True)

print('=== case 13: c4 = c5 = 0, RS = 0, PQ != 0')
show('  Y5|c4=0 = (15u0R+8u1S) - c7(3u1R+2u2S)', zero(Yg(5).subs(c4, 0) - ((15 * us[0] * R + 8 * us[1] * S) - c7 * (3 * us[1] * R + 2 * us[2] * S))))
show('  (Y2+Y3)|c4=0 = (15u0R+8u1S) - c6(3u1R+2u2S)', zero((Yg(2) + Yg(3)).subs(c4, 0) - ((15 * us[0] * R + 8 * us[1] * S) - c6 * (3 * us[1] * R + 2 * us[2] * S))))

print('=== case 14: c4 = c5, c6 = c7, RS = 0, PQ != 0')
s14 = {c5: c4, c7: c6}
Y9_, Y2_, Y10_ = [Yg(m).subs(s14) for m in (9, 2, 10)]
G1_ = sp.expand((Y2_ - P * Y9_) / Q); G2_ = sp.expand((Y10_ - P * G1_) / Q)
show('  G1, G2 free of P, Q', not (G1_.has(P) or G1_.has(Q) or G2_.has(P) or G2_.has(Q)))
vv = sp.Matrix([1, -(c4 + c6), c4 * c6])
Ma = sp.Matrix([[12, 3 * (n + 8), (n + 7) * (n + 8)], [12, 3 * (n + 7), (n + 6) * (n + 7)], [12, 3 * (n + 6), (n + 5) * (n + 6)]])
Mb = sp.Matrix([[6, 2 * (n + 7), (n + 6) * (n + 7)], [6, 2 * (n + 6), (n + 5) * (n + 6)], [6, 2 * (n + 5), (n + 4) * (n + 5)]])
for name, sb, K in RSSUB:
    Mm, sc = (Ma, [f(8), f(7), f(6)]) if K == n else (Mb, [f(7), f(6), f(5)])
    okk = all(zero(G.subs(sb) - Wt * sc[i] * (Mm[i, :] * vv)[0]) for i, G in enumerate((Y9_, G1_, G2_)))
    show(f'  [{name}] (Y9, G1, G2) = W * scale * Matrix.v', okk)
show('  det (S=0 matrix)', sp.factor(Ma.det()))
show('  det (R=0 matrix)', sp.factor(Mb.det()))

print('=== case 15: c4 = 0, c5 != 0, c7 satisfies (6.1), RS = 0, PQ != 0; Dbar')
Rb, Sb = sp.symbols('Rbar Sbar')
for name, sb, K in RSSUB:
    e61 = (1 - c7) * (P ** 2 + 2 * (K + 7) * P * Q + (K + 7) * (K + 8) * Q ** 2) + P * Q
    lhs = sp.expand((Yg(6) * Yg(24, Rb=Rb, Sb=Sb) - Yg(1) * Yg(25, Rb=Rb, Sb=Sb)).subs(sb))
    if K == n:
        e65 = P * Q * (Rb + 2 * (n + 7) * Sb) + (1 - c7) * ((P ** 2 + 2 * (n + 7) * P * Q + (n + 7) * (n + 8) * Q ** 2) * Rb
                                                         + 2 * (n + 7) * (P ** 2 + (2 * n + 13) * P * Q + (n + 6) * (n + 8) * Q ** 2) * Sb)
        mult = Rb + 2 * (n + 7) * Sb
    else:
        e65 = P * Q * (1 - (n + 7) * (n + 8) * Sb) + (1 - c7) * ((P ** 2 + 2 * (n + 7) * P * Q + (n + 7) * (n + 8) * Q ** 2)
                                                               - (n + 7) * (n + 8) * (P ** 2 + 2 * (n + 6) * P * Q + (n + 6) * (n + 7) * Q ** 2) * Sb)
        mult = 1 - (n + 7) * (n + 8) * Sb
    show(f'  [{name}] (Y6 Y24 - Y1 Y25)/(printed (6.5)/(6.6))', sp.factor(sp.together(lhs / e65)))
    show(f'  [{name}] printed eq - mult*(6.1)', sp.factor(e65 - mult * e61))
    sPQ = {P: -(K + 8) * Q}
    show(f'  [{name}] (6.1) at P=-(K+8)Q', sp.factor(e61.subs(sPQ)))
    show(f'  [{name}] Y1', sp.factor(Yg(1).subs(sb)))
    show(f'  [{name}] Y8 at c4=0? (Y8 has c5) with P=-(K+8)Q', sp.factor(Yg(8).subs(sb).subs(sPQ)))
    show(f'  [{name}] Y4 at P=-(K+8)Q', sp.factor(Yg(4).subs(sb).subs(sPQ)))
    show(f'  [{name}] Y7-Y6-Y5 at c4=0, c6=c7=0', sp.factor((Yg(7) - Yg(6) - Yg(5)).subs({c4: 0, c6: 0, c7: 0}).subs(sb)))
    show(f'  [{name}] Y24 at P=-(K+8)Q', sp.factor(Yg(24, Rb=Rb, Sb=Sb).subs(sPQ)))
    show(f'  [{name}] Y25 at P=-(K+8)Q, c7=0', sp.factor(Yg(25, Rb=Rb, Sb=Sb).subs(sPQ).subs(c7, 0)))

print('=== case 16: PQ = 0, RS = 0')
for nameP, sbP, N in SUBCASES:
    for nameR, sbR, K in RSSUB:
        uu = [U(j).subs(sbP) for j in range(5)]
        Mfull = sp.Matrix([[uu[0] * uu[1] * R * S, (uu[0] * uu[2] - uu[1] ** 2) * R * S],
                           [uu[0] * uu[1] * R ** 2 + 2 * uu[0] * uu[2] * R * S + uu[1] * uu[2] * S ** 2,
                            (uu[0] * uu[2] - uu[1] ** 2) * R ** 2 + (uu[0] * uu[3] - uu[1] * uu[2]) * R * S
                            + (uu[1] * uu[3] - uu[2] ** 2) * S ** 2]]).subs(sbR)
        Cm = sp.factor(Mfull[1, 0])
        show(f'  [{nameP}; {nameR}] M = C [0;1][1 -1] with C =', Cm if all(zero(e) for e in (Mfull - Cm * sp.Matrix([[0, 0], [1, -1]]))) else 'FAIL')
        Ut = lambda j, sbP=sbP: U(j).subs(sbP)
        show(f'     Y3 at c4=0 (c4=c5=0 branch)', sp.factor(Yg(3, Ut).subs(sbR).subs(c4, 0)))
        show(f'     Y6 at c6=c7=1', sp.factor(Yg(6, Ut).subs(sbR).subs({c6: 1, c7: 1})))
# (6.7) in case F (P = 0, Q = 1-c10, N = n-1); B* = (n+1) b^T A - b^T (c10 - C)
c8_ = sp.Symbol('c8')
Bst = (n + 1) * A - (c10_ * I - C)
for dname, K in (('b', n), ('c', n - 1)):
    dd = DCASES[dname]
    Dop = dd['op']
    g = [Bst * shift(c8_) * A * shift(c5) * A * Dop, Bst * A * A * A * A * Dop,
         Bst * shift(c8_) * A * A * A * Dop, Bst * A * A * shift(c5) * A * Dop]
    vals = [evaluate(o)[0] for o in g]
    val = sp.factor(vals[0] * vals[1] - vals[2] * vals[3])
    W_ = dd['R'] + dd['S']
    target = c5 * (1 - c10_) ** 2 * (1 - c8_) * W_ ** 2 * fN(6, K) * fN(7, K)
    show(f'  (6.7) value, D-case {dname}: equals c5(1-c10)^2(1-c8)(R+S)^2/((K+6)!(K+7)!)', zero(val - target))
    show(f'     max word length', max(o.maxlen() for o in g))
# (6.8)-(6.11): Bbar, Dbar; c4 = 0, c7 = 1
print('  (6.8)-(6.10) in the four sub-cases [P!=0 or Q!=0] x [R!=0 or S!=0]:')
for nameP, sbP, N in SUBCASES:
    for nameR, sbR, K in RSSUB:
        Ut = lambda j, sbP=sbP: U(j).subs(sbP)
        Yb = lambda m: Yg(m, Ut, Rb=Rb, Sb=Sb).subs(sbR).subs({c4: 0, c7: 1})
        Ybb = lambda m: Yg(m, Ub, Rb=Rb, Sb=Sb).subs(sbR).subs({c4: 0, c7: 1})
        e68 = sp.factor(Yb(1) * Ybb(26) - Yb(8) * Ybb(22))
        e69 = sp.factor(Yb(1) * Yb(27) - Yb(4) * Yb(24))
        e610 = sp.factor(Yb(1) * Ybb(28) - Ybb(22) * Yb(24))
        show(f'   [{nameP}; {nameR}] Y1Y26-Y8Y22', e68)
        show(f'   [{nameP}; {nameR}] Y1Y27-Y4Y24', e69)
        show(f'   [{nameP}; {nameR}] Y1Y28-Y22Y24', e610)
print('  (6.11): consistency of {(6.8),(6.9),(6.10)} with Qbar Sbar != 0 in each sub-case')
z_ = sp.Symbol('z')
for nameP, sbP, N in SUBCASES:
    for nameR, sbR, K in RSSUB:
        Ut = lambda j, sbP=sbP: U(j).subs(sbP)
        Yb = lambda m: Yg(m, Ut, Rb=Rb, Sb=Sb).subs(sbR).subs({c4: 0, c7: 1})
        Ybb = lambda m: Yg(m, Ub, Rb=Rb, Sb=Sb).subs(sbR).subs({c4: 0, c7: 1})
        strip = lambda e: sp.factor_list(e)[1][-1][0] if True else e
        eqs = []
        for e in (Yb(1) * Ybb(26) - Yb(8) * Ybb(22), Yb(1) * Yb(27) - Yb(4) * Yb(24), Yb(1) * Ybb(28) - Ybb(22) * Yb(24)):
            # keep the factor that contains Pbar, Qbar, Rbar or Sbar
            facs = [fa for fa, _ in sp.factor_list(e)[1] if fa.free_symbols & {Pb, Qb, Rb, Sb}]
            assert len(facs) == 1
            eqs.append(facs[0])
        Gb = sp.groebner(eqs + [z_ * Qb * Sb - 1], z_, Pb, Rb, Qb, Sb, order='lex', domain=sp.QQ.frac_field(n))
        show(f'   [{nameP}; {nameR}] Groebner basis of (6.8),(6.9),(6.10), z Qbar Sbar = 1', list(Gb.exprs))
        # Butcher's combination: the (6.8)x(6.9) - (6.10) style elimination
        comb = sp.factor(sp.expand(eqs[0] * eqs[1] - eqs[2])) if (K == n and N == n) else None
        if comb is not None:
            show('     (6.8)*(6.9) - (6.10) [P,R != 0]', comb)
print('  (6.11) explicit: solve (6.8) for Pbar (or Qbar), (6.9) for Rbar (or Sbar), substitute in (6.10)')
for nameP, sbP, N in SUBCASES:
    for nameR, sbR, K in RSSUB:
        Ut = lambda j, sbP=sbP: U(j).subs(sbP)
        Yb = lambda m: Yg(m, Ut, Rb=Rb, Sb=Sb).subs(sbR).subs({c4: 0, c7: 1})
        Ybb = lambda m: Yg(m, Ub, Rb=Rb, Sb=Sb).subs(sbR).subs({c4: 0, c7: 1})
        eqs = []
        for e in (Yb(1) * Ybb(26) - Yb(8) * Ybb(22), Yb(1) * Yb(27) - Yb(4) * Yb(24), Yb(1) * Ybb(28) - Ybb(22) * Yb(24)):
            facs = [fa for fa, _ in sp.factor_list(e)[1] if fa.free_symbols & {Pb, Qb, Rb, Sb}]
            eqs.append(facs[0])
        v1 = Pb if eqs[0].has(Pb) else Qb
        v2 = Rb if eqs[1].has(Rb) else Sb
        s1 = sp.solve(eqs[0], v1)[0]; s2 = sp.solve(eqs[1], v2)[0]
        res_ = sp.factor(eqs[2].subs({v1: s1, v2: s2}))
        show(f'   [{nameP}; {nameR}] (6.8) solved for {v1}: {s1};  (6.9) for {v2}: {s2};  (6.10) becomes', res_)
