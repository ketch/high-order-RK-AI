"""Independent check of the auxiliary sums of cases 10, 12, 16 and of the end of case 16.
Moment values via check1985_engine (only words of length <= 6, i.e. only Cat n 8 10)."""
import sympy as sp
from check1985_engine import (n, fac_ratio as fr, mul, add, scal, A, Cs, sC, Apow, ONE, evaluate, maxlen)
from check1985_cases import Ytab, frx, P, Q, R, S, c4, c5, c6, c7, c8, c9, c10, Pb, Qb, Rb, Sb

ex = sp.expand; fac = sp.factor
al, be, ga, de, mu, nu, c2 = sp.symbols('alpha beta gamma delta mu nu c2')
b6, b7 = sp.symbols('beta6 beta7')   # B6 and B7*a76 as free scalars
d5, d4 = sp.symbols('delta5 delta4')  # D5 and a54*D4 as free scalars

# B-cases (free scalars), D-cases
Bc = {
    'A': (lambda: add(scal(al, Apow(2)), scal(-be, mul(sC(c10), A))), al - (n + 1) * be, be * (1 - c10)),
    'B': (lambda: mul(A, sC(c8)), n + 2, -(1 - c8)),
    'C': (lambda: add(scal(ga, mul(sC(1), A)), scal(-de, mul(sC(1), sC(c9)))), (n + 1) * (ga - (n + 2) * de), (n + 1) * de * (1 - c9)),
    'D': (lambda: mul(sC(1), A), n + 1, sp.Integer(0)),
    'E': (lambda: add(scal(n + 2, mul(sC(1), A)), scal(-1, mul(sC(1), sC(c9)))), sp.Integer(0), (n + 1) * (1 - c9)),
    'F': (lambda: add(scal(n + 1, Apow(2)), scal(-1, mul(sC(c10), A))), sp.Integer(0), 1 - c10),
}
Dc = {
    'a': (add(scal(mu, A), scal(-nu, Cs(c2))), mu - 2 * nu, nu * c2),
    'b': (A, sp.Integer(1), sp.Integer(0)),
    'c': (add(scal(2, A), scal(-1, Cs(c2))), sp.Integer(0), c2),
}


def inv_fac(j, shift):  # (n+8)!/(N+j)! with N = n - shift
    return frx(j - shift)


print('=== case 10: B* sums (B-case with PQ = 0) ===')
cases10 = [('B(c8=1)', 'B', {c8: 1}), ('D', 'D', {}), ('E', 'E', {}), ('F', 'F', {})]
for lab, bk, sb in cases10:
    Lf, P0, Q0 = Bc[bk]
    L = Lf()
    L = {w: ex(v.subs(sb)) for w, v in L.items()}
    P0 = P0.subs(sb); Q0 = ex(Q0.subs(sb))
    shift = 0 if Q0 == 0 else 1
    PQ = P0 + Q0
    Lstar = add(scal(b6 * (c7 - c6), mul(L, A)), scal(-b7, mul(L, sC(c7))))
    Ps = b6 * (c7 - c6) - (n - shift + 3) * b7; Qs = b7 * (1 - c7)
    f = lambda j: inv_fac(j, shift)
    for dl, (Dop, Rd, Sd) in Dc.items():
        ops = {'I1': mul(Lstar, Cs(c4), A, A), 'I2': mul(Lstar, Cs(c4), Dop), 'I3': mul(Lstar, Cs(c4), A, Dop)}
        ml = max(maxlen(o) for o in ops.values())
        I = {k_: evaluate(o) for k_, o in ops.items()}
        p1 = 4 * (Ps * f(8) + Qs * f(7)) - c4 * (Ps * f(7) + Qs * f(6))
        p2 = (3 * (Ps * f(7) + Qs * f(6)) - c4 * (Ps * f(6) + Qs * f(5))) * Rd + (2 * (Ps * f(6) + Qs * f(5)) - c4 * (Ps * f(5) + Qs * f(4))) * Sd
        p3 = (4 * (Ps * f(8) + Qs * f(7)) - c4 * (Ps * f(7) + Qs * f(6))) * Rd + (3 * (Ps * f(7) + Qs * f(6)) - c4 * (Ps * f(6) + Qs * f(5))) * Sd
        oks = [sp.simplify(I['I1'] - PQ * p1) == 0, sp.simplify(I['I2'] - PQ * p2) == 0, sp.simplify(I['I3'] - PQ * p3) == 0]
        print(f'  {lab} x {dl}: I1,I2,I3 == (P+Q) * printed RHS: {oks}  (max word length {ml})')
N = sp.Symbol('N')
Ps, Qs = sp.symbols('Ps Qs')
e52 = 4 * Ps + 4 * Qs * (N + 8) - c4 * (N + 8) * (Ps + Qs * (N + 7))
e53 = 3 * Ps + 3 * Qs * (N + 7) - c4 * (N + 7) * (Ps + Qs * (N + 6))
e54 = 2 * Ps + 2 * Qs * (N + 6) - c4 * (N + 6) * (Ps + Qs * (N + 5))
print('  (N+7)(N+6)(5.2)+(N+8)(N+7)(5.4)-2(N+8)(N+6)(5.3) =', fac(ex((N + 7) * (N + 6) * e52 + (N + 8) * (N + 7) * e54 - 2 * (N + 8) * (N + 6) * e53)))
print('  at P*=0: (N+6)(5.2)-(N+8)(5.3) =', fac(ex(((N + 6) * e52 - (N + 8) * e53).subs(Ps, 0))))
# Y1, Y6 when B7a76 = 0 = B6 => X1 = X6 = 0 (generic PQ=0: u_j = (P+Q)/(8-j+N)!)
for lab, z in [('Q=0', {Q: 0}), ('P=0', {P: 0})]:
    Y = Ytab(lambda j: (P * frx(8 - j) + Q * frx(7 - j)), R, S)
    y1 = fac(Y[1].subs(z));
    Nn = n if lab == 'Q=0' else n - 1
    y6 = fac(ex(Y[6].subs(z).subs(R, -(Nn + 8) * S)))
    print(f'  {lab}: Y1 = {y1};  Y6 at R=-(N+8)S: {y6}')

# H's and (5.5),(5.6)
print('  H_j moment values vs printed:')
for dl, (Dop, Rd, Sd) in Dc.items():
    oks = []
    for j in range(4):
        H = evaluate(mul(Apow(4 - j), Cs(c4), Dop))
        Hp = 3 * Rd * frx(8 - j) + 2 * Sd * frx(7 - j) - c4 * (Rd * frx(7 - j) + Sd * frx(6 - j))
        oks.append(sp.simplify(H - Hp) == 0)
    print(f'    D-case {dl}: {oks}')
Hs = lambda j: 3 * R * frx(8 - j) + 2 * S * frx(7 - j) - c4 * (R * frx(7 - j) + S * frx(6 - j))
YF = Ytab(lambda j: (Q * frx(7 - j)), R, S)   # case F: P = 0
y3 = ex(YF[3].subs({c5: c4})); y532 = ex((YF[5] - YF[3] - YF[2]).subs(c5, c4).subs(c7, 1))
print('  case F: Y3 == Q*H1:', ex(y3 - Q * Hs(1)) == 0)
print('  case F: Y5-Y3-Y2 (c5=c4, c7=1) == (1-c6)*(-Q*H2):', ex(y532 + (1 - c6) * Q * Hs(2)) == 0)
p55 = c4 * (n + 6) * (R + (n + 5) * S) - (3 * R + 2 * (n + 6) * S)
p56 = c4 * (n + 7) * (R + (n + 6) * S) - (3 * R + 2 * (n + 7) * S)
print('  (5.5)/H2 =', fac(sp.cancel(p55 / Hs(2))), '; (5.6)/H1 =', fac(sp.cancel(p56 / Hs(1))))
Hm = sp.Matrix([[3 * frx(8 - j), frx(7 - j), -frx(6 - j)] for j in range(4)])  # . [R, 2S-c4R, c4S]? check
vec = sp.Matrix([3 * R, 2 * S - c4 * R, -c4 * S])
Mh = sp.Matrix([[frx(8 - j), frx(7 - j), frx(6 - j)] for j in range(4)])
print('  H_j == [f(8-j), f(7-j), f(6-j)].[3R, 2S-c4R, -c4S]:', all(ex((Mh[j, :] * vec)[0] - Hs(j)) == 0 for j in range(4)))
print('  det rows {0,1,2} =', fac(Mh[0:3, :].det()), '; det rows {1,2,3} =', fac(Mh[1:4, :].det()))
# epsilon product: moment values
F1op = lambda D_: mul(sC(c10), Apow(3), Cs(c4), D_)
F2op = lambda D_: mul(sC(c10), sC(c9), A, Cs(c6), Cs(c4), D_)
F3op = lambda D_: mul(sC(c10), sC(c9), Apow(2), Cs(c4), D_)
F4op = lambda D_: mul(sC(c10), Apow(2), Cs(c6), Cs(c4), D_)
for dl, (Dop, Rd, Sd) in Dc.items():
    ops = [F1op(Dop), F2op(Dop), F3op(Dop), F4op(Dop)]
    ml = max(maxlen(o) for o in ops)
    Fv = [evaluate(o) for o in ops]
    E = ex(Fv[0] * Fv[1] - Fv[2] * Fv[3])
    H = [ex(Hs(j).subs({R: Rd, S: Sd})) for j in range(4)]
    target = ex(E + (n + 1) * (1 - c6) * (1 - c9) * (1 - c10) * H[0] * H[3])
    # membership in the ideal (H1, H2): Groebner over QQ(n)
    gens = sorted((target.free_symbols | set().union(*[h.free_symbols for h in H])) - {n}, key=str)
    G = sp.groebner([H[1], H[2]], *gens, order='grevlex', domain=sp.FractionField(sp.QQ, n) if hasattr(sp, 'FractionField') else 'QQ(n)')
    rem = G.reduce(target)[1]
    print(f'  eps-product, D-case {dl} (max word length {ml}): remainder mod (H1,H2) over Q(n) =', sp.simplify(rem))

print('\n=== case 12: D* sums (B-case with PQ != 0) ===')
for bk in ['A', 'B', 'C']:
    Lf, P0, Q0 = Bc[bk]
    L = Lf()
    for dl in ['b', 'c']:
        Dop, Rd, Sd = Dc[dl]
        shift = 0 if dl == 'b' else 1   # K = n - shift
        Dstar = add(scal(d5 * (c5 - c4), mul(A, Dop)), scal(-d4, mul(Cs(c4), Dop)))
        Rs = d5 * (c5 - c4) - (3 - shift) * d4; Ss = d4 * c4
        f = lambda j: frx(j - shift)
        J1 = evaluate(mul(Apow(3), sC(c7), Dstar))
        J2 = evaluate(mul(L, sC(c7), Dstar))
        J3 = evaluate(mul(L, A, sC(c7), Dstar))
        ml = max(maxlen(mul(Apow(3), sC(c7), Dstar)), maxlen(mul(L, sC(c7), Dstar)), maxlen(mul(L, A, sC(c7), Dstar)))
        RS = Rd + Sd
        # printed RHS (p. 536-537), with u-type weights
        pr1 = (4 + n) * (Rs * f(8) + Ss * f(7)) - (1 - c7) * (Rs * f(7) + Ss * f(6))
        pr2 = ((3 + n) * (Rs * f(7) + Ss * f(6)) - (1 - c7) * (Rs * f(6) + Ss * f(5))) * P0 + ((2 + n) * (Rs * f(6) + Ss * f(5)) - (1 - c7) * (Rs * f(5) + Ss * f(4))) * Q0
        pr3 = ((4 + n) * (Rs * f(8) + Ss * f(7)) - (1 - c7) * (Rs * f(7) + Ss * f(6))) * P0 + ((3 + n) * (Rs * f(7) + Ss * f(6)) - (1 - c7) * (Rs * f(6) + Ss * f(5))) * Q0
        oks = [sp.simplify(J1 - RS * pr1) == 0, sp.simplify(J2 - RS * pr2) == 0, sp.simplify(J3 - RS * pr3) == 0]
        print(f'  {bk} x {dl}: J1,J2,J3 == (R+S) * printed RHS: {oks}  (max word length {ml})')
K = sp.Symbol('K'); Rs_, Ss_ = sp.symbols('Rs Ss')
t = {}
t[8] = (4 + n) * (Rs_ + Ss_ * (K + 8)) - (1 - c7) * (K + 8) * (Rs_ + Ss_ * (K + 7))
t[7] = (3 + n) * (Rs_ + Ss_ * (K + 7)) - (1 - c7) * (K + 7) * (Rs_ + Ss_ * (K + 6))
t[6] = (2 + n) * (Rs_ + Ss_ * (K + 6)) - (1 - c7) * (K + 6) * (Rs_ + Ss_ * (K + 5))
comb = fac(ex((K + 7) * (K + 6) * t[8] + (K + 8) * (K + 7) * t[6] - 2 * (K + 8) * (K + 6) * t[7]))
print('  (K+7)(K+6)(6.2)+(K+8)(K+7)(6.4)-2(K+8)(K+6)(6.3) =', comb)
print('  at R*=0: (K+6)(6.2)-(K+8)(6.3) =', fac(ex(((K + 6) * t[8] - (K + 8) * t[7]).subs(Rs_, 0))))

print('\n=== case 16: (6.7) and the final step ===')
Lb = add(scal(n + 1, A), scal(-1, sC(c10)))   # B*^T = (n+1) b^T A - b^T (c10 - C)
for dl in ['b', 'c']:
    Dop, Rd, Sd = Dc[dl]
    shift = 0 if dl == 'b' else 1
    ops = [mul(Lb, Cs(c8), A, Cs(c5), A, Dop), mul(Lb, Apow(4), Dop), mul(Lb, Cs(c8), Apow(3), Dop), mul(Lb, Apow(2), Cs(c5), A, Dop)]
    G = [evaluate(o) for o in ops]
    val = fac(ex(G[0] * G[1] - G[2] * G[3]))
    claim = c5 * (1 - c10) ** 2 * (1 - c8) * (Rd + Sd) ** 2 * frx(6 - shift) * frx(7 - shift)
    print(f'  D-case {dl}: (6.7) moment value = {val};  equals claim: {sp.simplify(ex(G[0] * G[1] - G[2] * G[3]) - claim) == 0}  (max word length {max(maxlen(o) for o in ops)})')

for zl, z in [('P!=0,R!=0', {Q: 0, S: 0}), ('P!=0,S!=0', {Q: 0, R: 0}), ('Q!=0,R!=0', {P: 0, S: 0}), ('Q!=0,S!=0', {P: 0, R: 0})]:
    Y = Ytab(lambda j: (P * frx(8 - j) + Q * frx(7 - j)), R, S)
    Y = {m: ex(v.subs(z).subs({c4: 0, c7: 1})) for m, v in Y.items()}
    E1 = fac(ex(Y[1] * Y[26] - Y[8] * Y[22])); E2 = fac(ex(Y[1] * Y[27] - Y[4] * Y[24])); E3 = fac(ex(Y[1] * Y[28] - Y[22] * Y[24]))
    print(f'  {zl}:')
    print('    Y1Y26-Y8Y22 =', E1); print('    Y1Y27-Y4Y24 =', E2); print('    Y1Y28-Y22Y24 =', E3)
    # strip factors not involving Pb,Qb,Rb,Sb
    def core(e):
        fs = sp.factor_list(e)[1]
        return sp.Mul(*[f_ ** m_ for f_, m_ in fs if f_.free_symbols & {Pb, Qb, Rb, Sb}]), [f_ for f_, m_ in fs if not (f_.free_symbols & {Pb, Qb, Rb, Sb})]
    k1, o1 = core(E1); k2, o2 = core(E2); k3, o3 = core(E3)
    print('    removed factors:', o1, o2, o3)
    # solve k1 (linear in Pb) and k2 (linear in Rb), substitute in k3
    sPb = sp.solve(k1, Pb); sRb = sp.solve(k2, Rb)
    if sPb and sRb:
        r3 = fac(sp.together(k3.subs({Pb: sPb[0], Rb: sRb[0]})))
        print('    k3 after Pb from (6.8), Rb from (6.9):', r3)
    else:
        print('    could not solve for Pb/Rb:', k1, k2)
