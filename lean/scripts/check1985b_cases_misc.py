"""Second checker: cases 8, 9, 13, 15 of Butcher (1985) (pp. 533, 537-538), with every division listed.
Uses the abstract Y-values of check1985b_common (verified in check1985b_rows.log)."""
import sympy as sp
import check1985_engine as E
from check1985b_common import *

Y = Ytable()
PQ0 = [('Q=0 (N=n)', {Q: 0}, n), ('P=0 (N=n-1)', {P: 0}, n - 1)]
RS0 = [('S=0 (K=n)', {S: 0}, n), ('R=0 (K=n-1)', {R: 0}, n - 1)]

print('=== case 8: PQ = 0, RS != 0, c4 = c5, c6 = c7 (X7 = X10 = X11 = 0) ===')
p_, q_ = sp.symbols('p q')
for lab, z, Nn in PQ0:
    M = sp.Matrix([[20, 4 * (Nn + 8), (Nn + 7) * (Nn + 8)], [12, 3 * (Nn + 7), (Nn + 6) * (Nn + 7)], [6, 2 * (Nn + 6), (Nn + 5) * (Nn + 6)]])
    v = sp.Matrix([1, -(c4 + c6), c4 * c6])
    r = [ex((M[i, :] * v)[0]) for i in range(3)]
    s8 = {c5: c4, c7: c6}
    y11, y7, y10 = [ex(Y[m].subs(z).subs(s8)) for m in (11, 7, 10)]
    k11 = fac(sp.cancel(y11 / r[0]))
    sol7 = sp.solve(sp.Poly(ex(y7 - (p_ * R * r[0] + q_ * S * r[1])), c4, c6, R, S).coeffs(), [p_, q_], dict=True)
    sol10 = sp.solve(sp.Poly(ex(y10 - (p_ * R * r[1] + q_ * S * r[2])), c4, c6, R, S).coeffs(), [p_, q_], dict=True)
    print(f'  {lab}: Y11 = ({k11}) r1.v;  Y7 = p R r1.v + q S r2.v with {[{k: fac(w) for k, w in s.items()} for s in sol7]};'
          f'  Y10 = p R r2.v + q S r3.v with {[{k: fac(w) for k, w in s.items()} for s in sol10]};  det M = {fac(M.det())}')
print('  divisions: by the factor of Y11 (P or (n+8)Q), by q*S in Y7 and Y10 (needs S != 0, RS != 0), det M (N+3, N+4 != 0).')

print('\n=== case 9: B-case F (P = 0, Q = 1-c10, N = n-1), c8 != 1, B-tilde ===')
# index layer: X8 X20 = X1 X21 with B_8..10 = 0, Bt_8..10 = 0, D_1..3 = 0
Bv = {i: (sp.Symbol(f'B{i}') if i <= 7 else sp.Integer(0)) for i in E.S10}
Bt = {i: (sp.Symbol(f'Bt{i}') if i <= 7 else sp.Integer(0)) for i in E.S10}
Dv = {i: (sp.Symbol(f'D{i}') if i >= 4 else sp.Integer(0)) for i in E.S10}
def w(left, op, right):
    vv = E.apply_op(op, right)
    return sp.expand(sum(left[i] * vv[i] for i in E.S10))
W1, W8, W20, W21 = w(Bv, Apow(3), Dv), w(Bv, mul(A, Cs(c5), A), Dv), w(Bt, Apow(3), Dv), w(Bt, mul(A, Cs(c5), A), Dv)
print('  index: W8 W20 - W1 W21 =', sp.expand(W8 * W20 - W1 * W21))
Lt, Pt0, Qt0 = Btil_op()
zF = {P: 0, Q: 1 - c10, Pt: Pt0, Qt: Qt0}
V = R ** 2 + 2 * R * S * (n + 6) + S ** 2 * (n + 6) * (n + 7)
val = ex((Y[8] * Y[20] - Y[1] * Y[21]).subs(zF))
print('  Y8 Y20 - Y1 Y21 =', fac(val), ';  / (c5 V + R S) =', fac(sp.cancel(val / (c5 * V + R * S))))
print('  with (5.1) c4 V + R S = 0:  (c5 V + R S) - (c4 V + R S) = (c5 - c4) V;  V = 0 would give R S = 0 by (5.1).')
print('  divisions: (c10-1)^2 (case F: b10 a10,9 (1-c10) != 0), (c8-1) (branch), n+7, n+8, V.')
print('  note: c7 = 1 is not used in this step.')

print('\n=== case 13: PQ != 0, RS = 0, c4 = c5 = 0 (X2 = X3 = X5 = 0) ===')
for lab, z, Kk in RS0:
    y5 = ex(Y[5].subs(z).subs({c4: 0, c5: 0}))
    y23 = ex((Y[2] + Y[3]).subs(z).subs({c4: 0, c5: 0}))
    K1 = sp.Poly(y5, c7).coeff_monomial(c7); K0 = sp.Poly(y5, c7).coeff_monomial(1)
    print(f'  {lab}: Y5 = {fac(K0)} + c7*({fac(K1)});  Y2+Y3 - (same with c6) = {ex(y23 - (K0 + c6 * K1))}')
    # if K1 = 0 then K0 = 0: both linear in (P, Q); determinant
    Mk = sp.Matrix([[sp.Poly(K0, P, Q).coeff_monomial(P), sp.Poly(K0, P, Q).coeff_monomial(Q)],
                    [sp.Poly(K1, P, Q).coeff_monomial(P), sp.Poly(K1, P, Q).coeff_monomial(Q)]])
    print(f'     det of (K0, K1) in (P, Q) = {fac(Mk.det())}  (nonzero => K1 = K0 = 0 forces P = Q = 0)')
print('  so K1 != 0 and c6 K1 = c7 K1 = -K0 gives c6 = c7 -> case 14.')

print('\n=== case 15: PQ != 0, RS = 0, c4 = 0, c5 != 0, (6.1) ===')
# index layer X6 X24 = X1 X25 with Dbar_1..4 = 0 (c4 = 0)
Db = {i: (sp.Symbol(f'Db{i}') if i >= 5 else sp.Integer(0)) for i in E.S10}
W6, W24, W25 = w(Bv, mul(Cs(c7), Apow(2)), Dv), w(Bv, Apow(2), Db), w(Bv, mul(Cs(c7), A), Db)
print('  index: W6 W24 - W1 W25 =', sp.expand(W6 * W24 - W1 * W25))
for lab, z, Kk in RS0:
    e61 = (1 - c7) * (P ** 2 + 2 * (Kk + 7) * P * Q + (Kk + 7) * (Kk + 8) * Q ** 2) + P * Q
    Yz = {m: ex(v.subs(z).subs(c4, 0)) for m, v in Y.items()}
    e = ex(Yz[6] * Yz[24] - Yz[1] * Yz[25])
    if Kk == n:
        p65 = P * Q * (Rb + 2 * (n + 7) * Sb) + (1 - c7) * ((P ** 2 + 2 * (n + 7) * P * Q + (n + 7) * (n + 8) * Q ** 2) * Rb + 2 * (n + 7) * (P ** 2 + (2 * n + 13) * P * Q + (n + 6) * (n + 8) * Q ** 2) * Sb)
        mlt = Rb + 2 * (n + 7) * Sb
    else:
        p65 = P * Q * (1 - (n + 7) * (n + 8) * Sb) + (1 - c7) * ((P ** 2 + 2 * (n + 7) * P * Q + (n + 7) * (n + 8) * Q ** 2) - (n + 7) * (n + 8) * (P ** 2 + 2 * (n + 6) * P * Q + (n + 6) * (n + 7) * Q ** 2) * Sb)
        mlt = 1 - (n + 7) * (n + 8) * Sb
    print(f'  {lab}: (Y6Y24 - Y1Y25)/printed (6.5 or 6.6) = {fac(sp.cancel(e / p65))}')
    print(f'     printed - mult*(6.1) = {fac(ex(p65 - mlt * e61))};   (6.1) at c7 = 1: {fac(e61.subs(c7, 1))}')
    sP = {P: -(Kk + 8) * Q}
    print(f'     (6.1) at P = -(K+8)Q: {fac(ex(e61.subs(sP)))}')
    Yy = {m: ex(v.subs(sP).subs(c7, 0)) for m, v in Yz.items()}
    print(f'     at P = -(K+8)Q, c7 = 0: Y1 = {fac(Yy[1])}, Y8 = {fac(Yy[8])}, Y4 = {fac(Yy[4])}, '
          f'(Y7-Y6-Y5)|c6=0 = {fac(ex((Yy[7] - Yy[6] - Yy[5]).subs(c6, 0)))}')
    y24, y25 = fac(Yy[24]), fac(Yy[25])
    sol = sp.solve([Yy[24], Yy[25]], [Rb, Sb], dict=True) if Kk == n else sp.solve([Yy[24], Yy[25]], [Sb], dict=True)
    print(f'     Y24 = {y24}, Y25 = {y25};  common solutions: {sol}')
print('  divisions: Q, Sbar, c7-1, n+7 (K = n) / Q, c7-1 (K = n-1); then Q^2 (K+8) for c7 = 0; c5 for Y8, Y7-Y6-Y5;')
print('  R or S, Q for Y4.  c7 != 1 holds because (6.1) at c7 = 1 is PQ = 0.')
