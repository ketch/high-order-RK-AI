"""Independent check of cases 1-16 (pp. 530-540) for the blueprint.  Y's are (n+8)! * printed Y_m.
PQ = 0 is handled by setting Q = 0 (Butcher's N = n) or P = 0 (N = n-1) directly in u_j; RS = 0 by
S = 0 (K = n) or R = 0 (K = n-1)."""
import sympy as sp
from check1985_engine import (n, fac_ratio as fr, mul, add, scal, A, Cs, sC, Apow, ONE, evaluate,
                              maxlen)

P, Q, R, S, c4, c5, c6, c7, c8, c9, c10, k = sp.symbols('P Q R S c4 c5 c6 c7 c8 c9 c10 k')
Pb, Qb, Rb, Sb = sp.symbols('Pb Qb Rb Sb')
ex = sp.expand
fac = sp.factor


def frx(j):  # (n+8)!/(n+j)!, any integer j
    return fr(j) if j <= 8 else 1 / sp.prod([n + i for i in range(9, j + 1)])


def u(j):
    return P * frx(8 - j) + Q * frx(7 - j)


def ub(j):
    return frx(8 - j) + Pb * frx(7 - j) + Qb * frx(6 - j)


def Fct(j):
    return frx(j)


def Ytab(u, R, S):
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
    Y[12] = 5 * u(0) - c6 * u(1)
    Y[13] = (4 * R * Fct(8) + 3 * S * Fct(7)) - c6 * (R * Fct(7) + S * Fct(6))
    Y[14] = (12 * u(0) * R + 6 * u(1) * S) - (c5 + c6) * (3 * u(1) * R + 2 * u(2) * S) + c5 * c6 * (u(2) * R + u(3) * S)
    Y[15] = (3 * u(1) * R + 2 * u(2) * S) - c5 * (u(2) * R + u(3) * S)
    Y[16] = (4 * u(1) * R + 3 * u(2) * S) - c5 * (u(2) * R + u(3) * S)
    Y[17] = 4 * u(0) - c4 * u(1)
    Y[18] = (3 * R * Fct(8) + 2 * S * Fct(7)) - c4 * (R * Fct(7) + S * Fct(6))
    Y[19] = (20 * u(0) * R + 12 * u(1) * S) - (c4 + c6) * (4 * u(1) * R + 3 * u(2) * S) + c4 * c6 * (u(2) * R + u(3) * S)
    Y[22] = ub(0) * R + ub(1) * S
    Y[23] = (3 * ub(0) * R + 2 * ub(1) * S) - c4 * (ub(1) * R + ub(2) * S)
    Y[24] = u(0) + u(1) * Rb + u(2) * Sb
    Y[25] = (5 * u(0) + 4 * u(1) * Rb + 3 * u(2) * Sb) - c7 * (u(1) + u(2) * Rb + u(3) * Sb)
    Y[26] = (4 * ub(0) * R + 3 * ub(1) * S) - c5 * (ub(1) * R + ub(2) * S)
    Y[27] = (4 * u(0) + 3 * u(1) * Rb + 2 * u(2) * Sb) - c6 * (u(1) + u(2) * Rb + u(3) * Sb)
    Y[28] = ub(0) + ub(1) * Rb + ub(2) * Sb
    return {m: ex(v) for m, v in Y.items()}


Y = Ytab(u, R, S)
u0, u1, u2, u3 = [u(j) for j in range(4)]
D_ = ex(u1 ** 2 - u0 * u2)
d = ex(u0 * u1 * u3 - 2 * u0 * u2 ** 2 + u1 ** 2 * u2)


def say(label, cond):
    print(f'{label}: {cond}')


print('=== two u_j vanish => P = Q = 0: 2x2 determinants (scaled) ===')
for i in range(5):
    for j in range(i + 1, 6):
        det = fac(sp.Matrix([[frx(8 - i), frx(7 - i)], [frx(8 - j), frx(7 - j)]]).det())
        print(f'  (u{i},u{j}): {det}')
print('recurrence u2 = 2(n+7)u1-(n+7)(n+8)u0:', ex(u2 - 2 * (n + 7) * u1 + (n + 7) * (n + 8) * u0) == 0)

print('\n=== case 1 (R = u1 k, S = -u0 k) ===')
s1 = {R: u1 * k, S: -u0 * k}
Ys = {m: ex(v.subs(s1)) for m, v in Y.items() if m <= 19}
say('Y3 == k(u0u1 - c4 D)', ex(Ys[3] - k * (u0 * u1 - c4 * D_)) == 0)
say('Y6 == k(u0u1 - c7 D)', ex(Ys[6] - k * (u0 * u1 - c7 * D_)) == 0)
E5 = c4 * c7 * (u1 * u2 - u0 * u3) - c4 * (4 * u1 ** 2 - 3 * u0 * u2) - c7 * (3 * u1 ** 2 - 2 * u0 * u2) + 7 * u0 * u1
say('Y5 == k*E5 (printed)', ex(Ys[5] - k * E5) == 0)
say('Y5 == -k*E5 (printed)', ex(Ys[5] + k * E5) == 0)
# E5 * D^2 with c4 D = c7 D = u0 u1
U0, U1, U2, U3, X4, X7 = sp.symbols('U0 U1 U2 U3 X4 X7')  # X4 = c4 D, X7 = c7 D
E5g = X4 * X7 * (U1 * U2 - U0 * U3) - X4 * (4 * U1 ** 2 - 3 * U0 * U2) * (U1 ** 2 - U0 * U2) - X7 * (3 * U1 ** 2 - 2 * U0 * U2) * (U1 ** 2 - U0 * U2) + 7 * U0 * U1 * (U1 ** 2 - U0 * U2) ** 2
val = fac(ex(E5g.subs({X4: U0 * U1, X7: U0 * U1})))
print('  E5*D^2 at c4D=c7D=u0u1 (u_j free):', val)

print('\n=== case 2 (a54 D4 = 0) ===')
say('Y4 == k(u0u1 - c6 D)', ex(Ys[4] - k * (u0 * u1 - c6 * D_)) == 0)
# a54 = 0: Y12, Y13, Y4 with c7 = c6.  Use (u0,u1) as coordinates: P,Q <-> u0,u1 invertible.
V0, V1 = sp.symbols('V0 V1')
solPQ = sp.solve([u0 - V0, u1 - V1], [P, Q], dict=True)[0]
def inU(e):
    return sp.factor(sp.together(e.subs(solPQ)))
y12 = inU(Ys[12]); y13 = inU(Ys[13]); y4 = inU(Ys[4])
print('  Y12 =', y12); print('  Y13 =', y13); print('  Y4 =', y4)
c6s = sp.solve(y12, c6)[0]
r13 = fac(sp.numer(sp.together(y13.subs(c6, c6s)))); r4 = fac(sp.numer(sp.together(y4.subs(c6, c6s))))
print('  after c6 from Y12:', r13, '|', r4)

def common_zero_forces(polys, label):
    a_, b_ = [sp.factor(p / k) for p in polys]
    b_ = sp.factor(b_ / (-V0))
    print(f'  {label}: forms', a_, '|', b_, '| difference =', sp.factor(sp.expand(a_ - b_)))

common_zero_forces([r13, r4], 'case 2')

print('\n=== case 3 (D4 = 0, c6 = c7, c6 D = u0u1) ===')
say('Y7 - Y14 (c7=c6) == -k((c5+c6)D - 2u0u1)', ex((Ys[7] - Ys[14]).subs(c7, c6) + k * ((c5 + c6) * D_ - 2 * u0 * u1)) == 0)
say('Y16 - Y15 == u1R+u2S == kD', ex((Y[16] - Y[15]).subs(s1) - k * D_) == 0 and ex(Y[16] - Y[15] - (u1 * R + u2 * S)) == 0)

print('\n=== case 4 (B7 a76 = 0) ===')
say('Y8 == k(u0u1 - c5 D)', ex(Ys[8] - k * (u0 * u1 - c5 * D_)) == 0)
y17 = inU(Ys[17]); y18 = inU(Ys[18]); y3 = inU(Ys[3])
c4s = sp.solve(y17, c4)[0]
r18 = fac(sp.numer(sp.together(y18.subs(c4, c4s)))); r3 = fac(sp.numer(sp.together(y3.subs(c4, c4s))))
print('  after c4 from Y17:', r18, '|', r3)
common_zero_forces([r18, r3], 'case 4')

print('\n=== case 5 (B7 = 0, c4 = c5) ===')
say('Y19 - Y2 == -k((c4+c6)D - 2u0u1)', ex(Ys[19] - Ys[2] + k * ((c4 + c6) * D_ - 2 * u0 * u1)) == 0)

print('\n=== case 6 (PQ = 0, RS != 0) ===')
for lab, z in [('Q=0 (N=n)', {Q: 0}), ('P=0 (N=n-1)', {P: 0})]:
    Nn = n if lab.startswith('Q') else n - 1
    w = P + Q
    V = R ** 2 + 2 * R * S * (Nn + 7) + S ** 2 * (Nn + 7) * (Nn + 8)
    for lab2, lhs, rhs in [('(3.1)', Y[1] * Y[2] - Y[3] * Y[4], (R * S + c4 * V) * (1 - c6)),
                           ('(3.2)', Y[1] * Y[5] - Y[3] * Y[6], (R * S + c4 * V) * (1 - c7)),
                           ('(3.3)', Y[1] * Y[7] - Y[6] * Y[8], (R * S + c5 * V) * (1 - c7))]:
        q = sp.cancel(ex(lhs.subs(z)) / ex(rhs))
        print(f'  {lab} {lab2}: ratio = {fac(q)}')

print('\n=== case 7 (PQ = 0, c6 = c7 = 1) ===')
for lab, z, Nn in [('Q=0', {Q: 0}, n), ('P=0', {P: 0}, n - 1)]:
    y56 = fac(ex((Y[5] + Y[6]).subs(z).subs(c7, 1)))
    y7 = fac(ex(Y[7].subs(z).subs({c7: 1, c6: 1})))
    tgt4 = c4 * (Nn + 8) * (R + (Nn + 7) * S) - (4 * R + 3 * (Nn + 8) * S)
    tgt5 = tgt4.subs(c4, c5)
    print(f'  {lab}: (Y5+Y6)/target =', fac(sp.cancel(y56 / tgt4)), '; Y7/target =', fac(sp.cancel(y7 / tgt5)))
    print(f'  {lab}: 4R+3(N+8)S at R=-(N+7)S:', fac((4 * R + 3 * (Nn + 8) * S).subs(R, -(Nn + 7) * S)))

print('\n=== case 8 (PQ = 0, c4 = c5, c6 = c7) ===')
v1, v2, v3 = sp.symbols('v1 v2 v3')  # v = (1, -(c4+c6), c4c6)
for lab, z, Nn in [('Q=0', {Q: 0}, n), ('P=0', {P: 0}, n - 1)]:
    rows = sp.Matrix([[20, 4 * (Nn + 8), (Nn + 7) * (Nn + 8)], [12, 3 * (Nn + 7), (Nn + 6) * (Nn + 7)], [6, 2 * (Nn + 6), (Nn + 5) * (Nn + 6)]])
    vv = sp.Matrix([1, -(c4 + c6), c4 * c6])
    r1, r2, r3 = [ex((rows[i, :] * vv)[0]) for i in range(3)]
    sub8 = {c5: c4, c7: c6}
    y11 = ex(Y[11].subs(z).subs(sub8)); y7 = ex(Y[7].subs(z).subs(sub8)); y10 = ex(Y[10].subs(z).subs(sub8))
    a11 = sp.cancel(y11 / r1)
    # y7 = alpha*(R r1 + beta S r2)?  solve for structure
    a7 = sp.solve(sp.Poly(ex(y7 - (sp.Symbol('p') * R * r1 + sp.Symbol('q') * S * r2)), c4, c6, R, S).coeffs(), [sp.Symbol('p'), sp.Symbol('q')], dict=True)
    a10 = sp.solve(sp.Poly(ex(y10 - (sp.Symbol('p') * R * r2 + sp.Symbol('q') * S * r3)), c4, c6, R, S).coeffs(), [sp.Symbol('p'), sp.Symbol('q')], dict=True)
    print(f'  {lab}: Y11 = ({fac(a11)}) r1.v ; Y7 = p R r1.v + q S r2.v with {a7}; Y10 = p R r2.v + q S r3.v with {a10}; det = {fac(rows.det())}')

print('\n=== case 9 (case F, c8 != 1, c7 = 1) ===')
# moment layer: Y20, Y21 with B-tilde u~_j = Pt/(7-j+n)! + Qt/(6-j+n)!
Pt = (n + 1) * (1 - c10); Qt = -(1 - c8) * (1 - c10)
ut = lambda j: Pt * frx(7 - j) + Qt * frx(6 - j)
Y20 = ex(ut(0) * R + ut(1) * S); Y21 = ex((4 * ut(0) * R + 3 * ut(1) * S) - c5 * (ut(1) * R + ut(2) * S))
zF = {P: 0, Q: 1 - c10}
V = R ** 2 + 2 * R * S * (n + 6) + S ** 2 * (n + 6) * (n + 7)   # N = n-1
val = fac(ex((Y[8] * Y20 - Y[1] * Y21).subs(zF)))
print('  Y8 Y20 - Y1 Y21 =', val)
print('  divided by (c5 V + RS):', fac(sp.cancel(val / (c5 * V + R * S))))

print('\n=== case 11 ===')
for lab, z, Nn in [('Q=0 (N=n)', {Q: 0}, n), ('P=0 (N=n-1)', {P: 0}, n - 1)]:
    V = R ** 2 + 2 * R * S * (Nn + 7) + S ** 2 * (Nn + 7) * (Nn + 8)
    uz = lambda j: u(j).subs(z)
    e57 = ex((Y[3] * Y[22] - Y[1] * Y[23]).subs(z))
    U0_, U1_, U2_ = uz(0), uz(1), uz(2); B0, B1, B2 = ub(0), ub(1), ub(2)
    p57 = ex((U0_ * B1 - B0 * U1_) * R * S + c4 * ((U0_ * B1 - B0 * U1_) * R ** 2 + (U0_ * B2 - B0 * U2_) * R * S + (U1_ * B2 - U2_ * B1) * S ** 2))
    print(f'  {lab}: Y3Y22-Y1Y23 == (5.7):', ex(e57 - p57) == 0)
    res = fac(ex(p57 - (U0_ * B1 - B0 * U1_) * (c4 * V + R * S)))
    print(f'  {lab}: (5.7) - (u0ub1-ub0u1)(5.1) =', res)
    sR = {R: -(Nn + 8) * S}
    print(f'  {lab}: (5.1) at R=-(N+8)S:', fac(ex((c4 * V + R * S).subs(sR))))
    yz = {m: ex(v.subs(z).subs(sR).subs({c4: 1, c7: 1})) for m, v in Y.items()}
    print(f'  {lab}: Y1 =', fac(yz[1]), '; Y8 =', fac(yz[8]), '; Y4 =', fac(yz[4]))
    print(f'  {lab}: (Y2+Y3-Y5) at c5=1 =', fac(ex((yz[2] + yz[3] - yz[5]).subs(c5, 1))))
    print(f'  {lab}: Y22 =', fac(yz[22]), '; Y23 =', fac(yz[23]))

print('\n=== case 12 (RS = 0, PQ != 0) ===')
for lab, z, Kk in [('S=0 (K=n)', {S: 0}, n), ('R=0 (K=n-1)', {R: 0}, n - 1)]:
    w1 = P ** 2 + (2 * Kk + 15) * P * Q + (Kk + 7) * (Kk + 8) * Q ** 2
    w2 = -(P ** 2 + 2 * (Kk + 7) * P * Q + (Kk + 7) * (Kk + 8) * Q ** 2)
    for lab2, lhs, (p_, q_) in [('(3.1)', Y[1] * Y[2] - Y[3] * Y[4], (c4, c6)), ('(3.2)', Y[1] * Y[5] - Y[3] * Y[6], (c4, c7)),
                                ('(3.3)', Y[1] * Y[7] - Y[6] * Y[8], (c5, c7))]:
        print(f'  {lab} {lab2}: ratio to p*(w1+q*w2):', fac(sp.cancel(ex(lhs.subs(z)) / ex(p_ * (w1 + q_ * w2)))))
    print(f'  {lab}: w1+w2 =', fac(w1 + w2))
    yz = {m: ex(v.subs(z)) for m, v in Y.items()}
    print(f'  {lab}: Y1 =', fac(yz[1]), '; Y3 =', fac(yz[3]))

print('\n=== case 13 (c4 = c5 = 0) ===')
say('Y2+Y3 at c4=0 == (15u0R+8u1S) - c6(3u1R+2u2S)', ex((Y[2] + Y[3]).subs(c4, 0) - ((15 * u0 * R + 8 * u1 * S) - c6 * (3 * u1 * R + 2 * u2 * S))) == 0)
say('Y5 at c4=0 == (15u0R+8u1S) - c7(3u1R+2u2S)', ex(Y[5].subs(c4, 0) - ((15 * u0 * R + 8 * u1 * S) - c7 * (3 * u1 * R + 2 * u2 * S))) == 0)

print('\n=== case 14 (c4 = c5, c6 = c7, RS = 0) ===')
for lab, z in [('S=0', {S: 0}), ('R=0', {R: 0})]:
    y2 = sp.Poly(ex(Y[2].subs(z)), P, Q); y10 = sp.Poly(ex(Y[10].subs(z)), P, Q)
    G1 = y2.coeff_monomial(Q); G2 = y10.coeff_monomial(Q)
    print(f'  {lab}: P-coef(Y2)==Y9:', ex(y2.coeff_monomial(P) - Y[9].subs(z)) == 0, ' P-coef(Y10)==G1:', ex(y10.coeff_monomial(P) - G1) == 0)
    s, pp = sp.symbols('s pp')
    eqs = [ex(e.subs({c6: 0}).subs(c4, 0)) for e in []]
    Mx = []
    for e in (Y[9].subs(z), G1, G2):
        e = ex(e)
        e2 = ex(e.subs({c4: s - c6}))  # c4 + c6 = s
        e2 = sp.Poly(ex(e2.subs(c6 * (s - c6), pp)), s, pp) if False else None
        # direct: e is linear in (1, c4+c6, c4c6)
        pol = sp.Poly(e, c4, c6)
        Mx.append([pol.coeff_monomial(1), pol.coeff_monomial(c4), pol.coeff_monomial(c4 * c6)])
        assert ex(pol.coeff_monomial(c4) - pol.coeff_monomial(c6)) == 0
    Mx = sp.Matrix(Mx)
    print(f'  {lab}: matrix (cols 1, c4+c6, c4c6):', Mx.applyfunc(fac).tolist(), ' det =', fac(Mx.det()))

print('\n=== case 15 (c4 = 0, c5 != 0, PQ != 0, RS = 0) ===')
for lab, z, Kk in [('S=0 (K=n)', {S: 0}, n), ('R=0 (K=n-1)', {R: 0}, n - 1)]:
    e61 = (1 - c7) * (P ** 2 + 2 * (Kk + 7) * P * Q + (Kk + 7) * (Kk + 8) * Q ** 2) + P * Q
    yz = {m: ex(v.subs(z).subs(c4, 0)) for m, v in Y.items()}
    e = fac(ex(yz[6] * yz[24] - yz[1] * yz[25]))
    print(f'  {lab}: Y6Y24 - Y1Y25 =', e)
    if Kk == n:
        p65 = P * Q * (Rb + 2 * (n + 7) * Sb) + (1 - c7) * ((P ** 2 + 2 * (n + 7) * P * Q + (n + 7) * (n + 8) * Q ** 2) * Rb + 2 * (n + 7) * (P ** 2 + (2 * n + 13) * P * Q + (n + 6) * (n + 8) * Q ** 2) * Sb)
        mult = Rb + 2 * (n + 7) * Sb
    else:
        p65 = P * Q * (1 - (n + 7) * (n + 8) * Sb) + (1 - c7) * ((P ** 2 + 2 * (n + 7) * P * Q + (n + 7) * (n + 8) * Q ** 2) - (n + 7) * (n + 8) * (P ** 2 + 2 * (n + 6) * P * Q + (n + 6) * (n + 7) * Q ** 2) * Sb)
        mult = 1 - (n + 7) * (n + 8) * Sb
    print(f'  {lab}: ratio to printed (6.5)/(6.6):', fac(sp.cancel(e / ex(p65))))
    print(f'  {lab}: printed - mult*(6.1) =', fac(ex(p65 - mult * e61)))
    sP = {P: -(Kk + 8) * Q}
    print(f'  {lab}: (6.1) at P=-(K+8)Q:', fac(ex(e61.subs(sP))))
    yy = {m: ex(v.subs(sP).subs(c7, 0)) for m, v in yz.items()}
    print(f'  {lab}: Y1 =', fac(yy[1]), '; Y8 =', fac(yy[8]), '; Y4 =', fac(yy[4]))
    print(f'  {lab}: Y7-Y6-Y5 at c6=0 =', fac(ex((yy[7] - yy[6] - yy[5]).subs(c6, 0))))
    print(f'  {lab}: Y24 =', fac(yy[24]), '; Y25 =', fac(yy[25]))

print('\n=== case 16 (PQ = 0, RS = 0) ===')
for zl, z in [('Q=0,S=0', {Q: 0, S: 0}), ('Q=0,R=0', {Q: 0, R: 0}), ('P=0,S=0', {P: 0, S: 0}), ('P=0,R=0', {P: 0, R: 0})]:
    r = [fac(ex((Y[1] * Y[2] - Y[3] * Y[4]).subs(z))), fac(ex((Y[1] * Y[5] - Y[3] * Y[6]).subs(z))), fac(ex((Y[1] * Y[7] - Y[6] * Y[8]).subs(z)))]
    print(f'  {zl}: (3.1),(3.2),(3.3) =', r)
    print(f'  {zl}: Y3 at c4=c5=0:', fac(ex(Y[3].subs(z).subs(c4, 0))), '; Y6 at c7=1:', fac(ex(Y[6].subs(z).subs(c7, 1))))
