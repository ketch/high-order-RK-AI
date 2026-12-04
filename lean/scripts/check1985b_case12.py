"""Second checker: case 12 of Butcher (1985), pp. 536-537.
Case 12: RS = 0, PQ != 0; split by M = (R+S)^2/(...) [0;1][w1, w2]; last subcase c4 != 0, c6 = c7, c5 != c4."""
import sympy as sp
import check1985_engine as E
from check1985b_common import *

K = sp.Symbol('K')
d5, d4 = sp.symbols('delta5 delta4')  # D5 and a54*D4 as free scalars in the moment layer
Rs, Ss = sp.symbols('Rstar Sstar')


def ffac(j, shift):  # (n+8)!/(K+j)!, K = n - shift
    m = j - shift
    return sp.prod([n + k for k in range(m + 1, 9)]) if m <= 8 else 1 / sp.prod([n + k for k in range(9, m + 1)])


Y = Ytable()
print('=== 12.0 the form of M and the split ===')
for lab, z, Kk in [('S=0 (K=n)', {S: 0}, n), ('R=0 (K=n-1)', {R: 0}, n - 1)]:
    w1 = P ** 2 + (2 * Kk + 15) * P * Q + (Kk + 7) * (Kk + 8) * Q ** 2
    w2 = -(P ** 2 + 2 * (Kk + 7) * P * Q + (Kk + 7) * (Kk + 8) * Q ** 2)
    r = []
    for lhs, (p_, q_) in [(Y[1] * Y[2] - Y[3] * Y[4], (c4, c6)), (Y[1] * Y[5] - Y[3] * Y[6], (c4, c7)), (Y[1] * Y[7] - Y[6] * Y[8], (c5, c7))]:
        r.append(fac(sp.cancel(ex(lhs.subs(z)) / ex(p_ * (w1 + q_ * w2)))))
    print(f'  {lab}: (3.1),(3.2),(3.3) / [c4(w1+c6w2), c4(w1+c7w2), c5(w1+c7w2)] =', r, '; w1+w2 =', fac(w1 + w2))
    e61 = (1 - c7) * (P ** 2 + 2 * (Kk + 7) * P * Q + (Kk + 7) * (Kk + 8) * Q ** 2) + P * Q
    print(f'  {lab}: (6.1) == w1 + c7 w2:', ex(e61 - (w1 + c7 * w2)) == 0)

print('\n=== 12.1 index layer: D*_1..D*_5 = 0 and the three sums vanish when c6 = c7 ===')
Bv = {i: (sp.Symbol(f'B{i}') if i <= 7 else sp.Integer(0)) for i in E.S10}
Dv = {i: (sp.Symbol(f'D{i}') if i >= 4 else sp.Integer(0)) for i in E.S10}
AD = E.applyA(Dv)
Dst = {i: sp.expand((E.c[5] - E.c[4]) * Dv[5] * AD[i] - E.a[5, 4] * Dv[4] * (E.c[i] - E.c[4]) * Dv[i]) for i in E.S10}
print('  D*_1..D*_5 =', [Dst[i] for i in range(1, 6)])
sub = {E.c[7]: E.c[6]}
w = {i: sp.expand((E.c[7] - E.c[i]) * Dst[i]) for i in E.S10}
A3w = E.applyA(E.applyA(E.applyA(w)))
Aw = E.applyA(w)
s1 = sp.expand(sum(E.b[i] * A3w[i] for i in E.S10).subs(sub))
s2 = sp.expand(sum(Bv[i] * w[i] for i in E.S10).subs(sub))
s3 = sp.expand(sum(Bv[i] * Aw[i] for i in E.S10).subs(sub))
print('  sum b_i a_ij a_jk a_kl (c7-c_l) D*_l, sum B_i (c7-c_i) D*_i, sum B_i a_ij (c7-c_j) D*_j at c7=c6:', s1, s2, s3)

print('\n=== 12.2 moment layer (concrete B-cases with PQ != 0, concrete D-cases with RS = 0) ===')
BC = Bcases(); DC = Dcases()
for bk in ['A', 'B', 'C']:
    L, P0, Q0 = BC[bk]
    for dk in ['b', 'c']:
        Dop, R0, S0 = DC[dk]
        shift = 0 if dk == 'b' else 1
        f = lambda j: ffac(j, shift)
        Dst_op = add(scal(d5 * (c5 - c4), mul(A, Dop)), scal(-d4, mul(Cs(c4), Dop)))
        Rst = d5 * (c5 - c4) - (3 - shift) * d4   # K+3-n
        Sst = d4 * c4
        ops = [mul(Apow(3), sC(c7), Dst_op), mul(L, sC(c7), Dst_op), mul(L, A, sC(c7), Dst_op)]
        vals = [evaluate(o) for o in ops]
        g = lambda k: Rst * f(k) + Sst * f(k - 1)  # R*/(K+k)! + S*/(K+k-1)!
        pr1 = (4 + n) * g(8) - (1 - c7) * g(7)
        pr2 = ((3 + n) * g(7) - (1 - c7) * g(6)) * P0 + ((2 + n) * g(6) - (1 - c7) * g(5)) * Q0
        pr3 = ((4 + n) * g(8) - (1 - c7) * g(7)) * P0 + ((3 + n) * g(7) - (1 - c7) * g(6)) * Q0
        ratios = [fac(sp.cancel(v / ex(r))) for v, r in zip(vals, (pr1, pr2, pr3))]
        print(f'  B-case {bk} x D-case {dk}: computed/printed = {ratios}; R+S = {R0 + S0}; max word length {max(maxlen(o) for o in ops)}')

print('\n=== 12.3 (6.2)-(6.4) and R* = S* = 0 ===')
h = lambda k: sp.prod([K + i for i in range(k + 1, 9)])  # (K+8)!/(K+k)!
gK = lambda k: Rs * h(k) + Ss * h(k - 1)
t = {}
t[2] = (4 + n) * (Rs + Ss * (K + 8)) - (1 - c7) * (K + 8) * (Rs + Ss * (K + 7))
t[3] = (3 + n) * (Rs + Ss * (K + 7)) - (1 - c7) * (K + 7) * (Rs + Ss * (K + 6))
t[4] = (2 + n) * (Rs + Ss * (K + 6)) - (1 - c7) * (K + 6) * (Rs + Ss * (K + 5))
print('  (K+8)!-scaled first RHS == (6.2):', ex((4 + n) * gK(8) - (1 - c7) * gK(7) - t[2]) == 0)
print('  (K+7)!-scaled [(3+n)(..) - (1-c7)(..)] == (6.3):', ex(((3 + n) * gK(7) - (1 - c7) * gK(6)) - t[3] * h(7)) == 0)
print('  (K+6)!-scaled [(2+n)(..) - (1-c7)(..)] == (6.4):', ex(((2 + n) * gK(6) - (1 - c7) * gK(5)) - t[4] * h(6)) == 0)
comb = fac(ex((K + 7) * (K + 6) * t[2] + (K + 8) * (K + 7) * t[4] - 2 * (K + 8) * (K + 6) * t[3]))
print('  (K+7)(K+6)(6.2) + (K+8)(K+7)(6.4) - 2(K+8)(K+6)(6.3) =', comb, ' at K=n:', fac(comb.subs(K, n)), ' at K=n-1:', fac(comb.subs(K, n - 1)))
c2_ = fac(ex(((K + 6) * t[2] - (K + 8) * t[3]).subs(Rs, 0)))
print('  at R*=0: (K+6)(6.2) - (K+8)(6.3) =', c2_, ' at K=n:', fac(c2_.subs(K, n)), ' at K=n-1:', fac(c2_.subs(K, n - 1)))

print('\n=== 12.4 a54 D4 = 0, D5 = 0  =>  Y1 = Y3 = 0  =>  c4 = 0 ===')
for lab, z in [('S=0', {S: 0}), ('R=0', {R: 0})]:
    y1 = fac(Y[1].subs(z)); y3 = fac(Y[3].subs(z))
    print(f'  {lab}: Y1 = {y1};  Y3 = {y3}')
    # solve Y1 = 0 for P (linear) and substitute into Y3
    Psol = sp.solve(Y[1].subs(z), P)[0]
    print(f'     P from Y1=0: {fac(Psol)};  Y3 there = {fac(ex(Y[3].subs(z).subs(P, Psol)))}')
