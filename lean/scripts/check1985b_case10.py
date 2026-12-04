"""Second checker: case 10 of Butcher (1985), pp. 533-535, and the blueprint's account of it.
Case 10: PQ = 0, RS != 0, c4 = c5, c6 != c7 (and (5.1) if entered from case 9)."""
import sympy as sp
import check1985_engine as E
from check1985b_common import *

N = sp.Symbol('N')
b6, b7 = sp.symbols('beta6 beta7')  # B6 and B7*a76 as free scalars in the moment layer
Ps, Qs = sp.symbols('Pstar Qstar')


def ffac(j, shift):  # (n+8)!/(N+j)!, N = n - shift
    m = j - shift
    return sp.prod([n + k for k in range(m + 1, 9)]) if m <= 8 else 1 / sp.prod([n + k for k in range(9, m + 1)])


print('=== 10.1 index layer: B*_6..B*_10 = 0 and the three B*-sums vanish when c5 = c4 ===')
Bv = {i: (sp.Symbol(f'B{i}') if i <= 7 else sp.Integer(0)) for i in E.S10}
Dv = {i: (sp.Symbol(f'D{i}') if i >= 4 else sp.Integer(0)) for i in E.S10}
BA = {j: sp.expand(sum(Bv[i] * E.a[i, j] for i in E.S10 if i > j)) for j in E.S10}
B6, B7a76 = Bv[6], Bv[7] * E.a[7, 6]
Bst = {j: sp.expand(B6 * (E.c[7] - E.c[6]) * BA[j] - B7a76 * Bv[j] * (E.c[7] - E.c[j])) for j in E.S10}
print('  B*_6..B*_10 =', [Bst[j] for j in range(6, 11)])
cvec = {i: E.c[i] for i in E.S10}
AAc = E.applyA(E.applyA(cvec))
AD = E.applyA(Dv)
sub = {E.c[5]: E.c[4]}
s1 = sp.expand(sum(Bst[i] * (E.c[i] - E.c[4]) * AAc[i] for i in E.S10).subs(sub))
s2 = sp.expand(sum(Bst[i] * (E.c[i] - E.c[4]) * Dv[i] for i in E.S10).subs(sub))
s3 = sp.expand(sum(Bst[i] * (E.c[i] - E.c[4]) * AD[i] for i in E.S10).subs(sub))
print('  sum B*_i(c_i-c4)a_ij a_jk c_k, sum B*_i(c_i-c4)D_i, sum B*_i(c_i-c4)a_ij D_j at c5=c4:', s1, s2, s3)

print('\n=== 10.2 moment layer of the three B*-sums (concrete B-cases with PQ = 0, concrete D-cases) ===')
BC = Bcases()
cases10 = [('B, c8=1', 'B', {c8: 1}), ('D', 'D', {}), ('E', 'E', {}), ('F', 'F', {})]
for lab, bk, sb in cases10:
    L, P0, Q0 = BC[bk]
    L = {w: ex(v.subs(sb)) for w, v in L.items()}
    P0, Q0 = ex(P0.subs(sb)), ex(Q0.subs(sb))
    assert ex(P0 * Q0) == 0
    shift = 0 if Q0 == 0 else 1
    f = lambda j: ffac(j, shift)
    Lst = add(scal(b6 * (c7 - c6), mul(L, A)), scal(-b7, mul(L, sC(c7))))
    Pst = b6 * (c7 - c6) - (n - shift + 3) * b7
    Qst = b7 * (1 - c7)
    for dk, (Dop, R0, S0) in Dcases().items():
        ops = [mul(Lst, Cs(c4), A, A), mul(Lst, Cs(c4), Dop), mul(Lst, Cs(c4), A, Dop)]
        vals = [evaluate(o) for o in ops]
        # printed right-hand sides (p. 533), (n+8)!-scaled
        g = lambda k: Pst * f(k) + Qst * f(k - 1)  # P*/(N+k)! + Q*/(N+k-1)!
        r1 = 4 * g(8) - c4 * g(7)
        r2 = (3 * g(7) - c4 * g(6)) * R0 + (2 * g(6) - c4 * g(5)) * S0
        r3 = (4 * g(8) - c4 * g(7)) * R0 + (3 * g(7) - c4 * g(6)) * S0
        ratios = [sp.factor(sp.cancel(v / ex(r))) for v, r in zip(vals, (r1, r2, r3))]
        print(f'  B-case {lab} x D-case {dk}: (computed)/(printed RHS) = {ratios}; P+Q = {fac(P0 + Q0)}; '
              f'max word length {max(maxlen(o) for o in ops)}')

print('\n=== 10.3 (5.2)-(5.4) from the printed right-hand sides, and P* = Q* = 0 ===')
G = lambda k: Ps / sp.ff(N + k, 1) if False else None
# multiply the printed RHS by (N+8)!, (N+7)!, (N+6)! respectively, using 1/(N+k)! = h(k)/(N+8)!
h = lambda k: sp.prod([N + i for i in range(k + 1, 9)])  # (N+8)!/(N+k)!
gN = lambda k: Ps * h(k) + Qs * h(k - 1)
RHS1 = 4 * gN(8) - c4 * gN(7)
RHS_I3 = lambda R_, S_: (4 * gN(8) - c4 * gN(7)) * R_ + (3 * gN(7) - c4 * gN(6)) * S_
RHS_I2 = lambda R_, S_: (3 * gN(7) - c4 * gN(6)) * R_ + (2 * gN(6) - c4 * gN(5)) * S_
e52 = 4 * Ps + 4 * Qs * (N + 8) - c4 * (N + 8) * (Ps + Qs * (N + 7))
e53 = 3 * Ps + 3 * Qs * (N + 7) - c4 * (N + 7) * (Ps + Qs * (N + 6))
e54 = 2 * Ps + 2 * Qs * (N + 6) - c4 * (N + 6) * (Ps + Qs * (N + 5))
print('  (N+8)!-scaled RHS1 == (5.2):', ex(RHS1 - e52) == 0)
print('  RHS of the third sum == R*(5.2) + S*(5.3)/(N+7):', ex(RHS_I3(R, S) - (R * e52 + S * e53 * h(7))) == 0)
print('  RHS of the second sum == R*(5.3)/(N+7) + S*(5.4)/((N+7)(N+6)):', ex(RHS_I2(R, S) - (R * e53 * h(7) + S * e54 * h(6))) == 0)
comb = fac(ex((N + 7) * (N + 6) * e52 + (N + 8) * (N + 7) * e54 - 2 * (N + 8) * (N + 6) * e53))
print('  (N+7)(N+6)(5.2) + (N+8)(N+7)(5.4) - 2(N+8)(N+6)(5.3) =', comb)
print('  at P*=0: (N+6)(5.2) - (N+8)(5.3) =', fac(ex(((N + 6) * e52 - (N + 8) * e53).subs(Ps, 0))))

print('\n=== 10.4 P* = Q* = 0 with c7 != 1  =>  contradiction (so c7 = 1) ===')
# then B7 a76 = 0 and B6 = 0, so X1 = X6 = 0.  Y with PQ = 0: u_j = (P+Q)/(8-j+N)!, use P+Q = 1 (nonzero factor).
Y = Ytable()
for lab, z, shift in [('Q=0 (N=n)', {Q: 0}, 0), ('P=0 (N=n-1)', {P: 0}, 1)]:
    y1 = fac(Y[1].subs(z));
    Rsol = sp.solve(Y[1].subs(z), R)
    y6 = fac(ex(Y[6].subs(z).subs(R, Rsol[0])))
    print(f'  {lab}: Y1 = {y1};  R from Y1 = 0: {fac(Rsol[0])};  Y6 there = {y6}')

print('\n=== 10.5 case F (P = 0, N = n-1), c5 = c4, c7 = 1: (5.5), (5.6) and H1, H2 ===')
Hm = lambda j: evaluate(mul(Apow(4 - j), Cs(c4), RD))  # abstract: b^T A^{4-j}(C-c4)(RA+S)c
for dk, (Dop, R0, S0) in Dcases().items():
    oks = [same(evaluate(mul(Apow(4 - j), Cs(c4), Dop)), Hm(j).subs({R: R0, S: S0})) for j in range(4)]
    printed = [3 * R0 * ffac(8 - j, 0) + 2 * S0 * ffac(7 - j, 0) - c4 * (R0 * ffac(7 - j, 0) + S0 * ffac(6 - j, 0)) for j in range(4)]
    okp = [same(evaluate(mul(Apow(4 - j), Cs(c4), Dop)), printed[j]) for j in range(4)]
    print(f'  D-case {dk}: H_j (concrete) == abstract: {oks}; == printed H_j (p. 534): {okp}')
H = [Hm(j) for j in range(4)]
zF = {P: 0}
y3 = ex(Y[3].subs(zF).subs(c5, c4))
y532 = ex((Y[5] - Y[3] - Y[2]).subs(zF).subs({c5: c4, c7: 1}))
print('  Y3 / H1 =', fac(sp.cancel(y3 / H[1])), ';  (Y5 - Y3 - Y2) / H2 =', fac(sp.cancel(y532 / H[2])))
p55 = c4 * (n + 6) * (R + (n + 5) * S) - (3 * R + 2 * (n + 6) * S)
p56 = c4 * (n + 7) * (R + (n + 6) * S) - (3 * R + 2 * (n + 7) * S)
print('  (5.5) / H2 =', fac(sp.cancel(p55 / H[2])), ';  (5.6) / H1 =', fac(sp.cancel(p56 / H[1])))
Mh = sp.Matrix([[ffac(8 - j, 0), ffac(7 - j, 0), ffac(6 - j, 0)] for j in range(4)])
vec = sp.Matrix([3 * R, 2 * S - c4 * R, -c4 * S])
print('  H_j == [f(8-j), f(7-j), f(6-j)] . [3R, 2S-c4R, -c4S]:', all(ex((Mh[j, :] * vec)[0] - H[j]) == 0 for j in range(4)))
print('  det rows {0,1,2} =', fac(Mh[0:3, :].det()), ';  det rows {1,2,3} =', fac(Mh[1:4, :].det()))

print('\n=== 10.6 the epsilon product (p. 535), with Butcher\'s weights ===')
# F1 = sum b_i(c10-c_i) a_ij a_jk a_kl (c_l-c4) D_l           = b^T (c10-C) A^3 (C-c4) D
# F2 = sum b_i(c10-c_i)(c9-c_i) a_ij (c6-c_j)(c_j-c4) D_j      = b^T (c10-C)(c9-C) A (c6-C)(C-c4) D
# F3 = sum b_i(c10-c_i)(c9-c_i) a_ij a_jk (c_k-c4) D_k         = b^T (c10-C)(c9-C) A^2 (C-c4) D
# F4 = sum b_i(c10-c_i) a_ij a_jk (c6-c_k)(c_k-c4) D_k         = b^T (c10-C) A^2 (c6-C)(C-c4) D
Fops = lambda Dop: [mul(sC(c10), Apow(3), Cs(c4), Dop), mul(sC(c10), sC(c9), A, sC(c6), Cs(c4), Dop),
                    mul(sC(c10), sC(c9), Apow(2), Cs(c4), Dop), mul(sC(c10), Apow(2), sC(c6), Cs(c4), Dop)]
# index layer: generic b, a, c (c1 = 0), D_1..D_3 = 0, c5 = c4
bvec = {i: E.b[i] for i in E.S10}
Fidx = []
for o in Fops(None if False else ONE):
    pass
def idx_val(Lop_right):
    # value of b^T (op) Dv, op applied to Dv
    v = E.apply_op(Lop_right, Dv)
    return sp.expand(sum(bvec[i] * v[i] for i in E.S10).subs(sub))
Fi = [idx_val(o) for o in Fops(ONE)]
for k, fi in enumerate(Fi):
    print(f'  index layer F{k+1} =', sp.factor(fi))
print('  index layer F1*F2 - F3*F4 =', sp.expand(Fi[0] * Fi[1] - Fi[2] * Fi[3]))
# moment layer: D ~ (RA+S)c, verified against concrete D-cases
for dk, (Dop, R0, S0) in Dcases().items():
    print(f'  D-case {dk}: concrete F_k == abstract F_k:',
          [same(evaluate(oc), evaluate(oa).subs({R: R0, S: S0})) for oc, oa in zip(Fops(Dop), Fops(RD))],
          ' max word length', max(maxlen(o) for o in Fops(Dop)))
Fv = [evaluate(o) for o in Fops(RD)]
e6, e9, e10 = 1 - c6, 1 - c9, 1 - c10
T = ex(Fv[0] * Fv[1] - Fv[2] * Fv[3])
# Butcher's printed claim: value = (n+1)H0((n+1)(n+2)(n+4)H0 - e6e9e10H3) - (n+1)(n+2)H0 (n+1)(n+4)H0 = -(n+1)e6e9e10 H0H3,
# "omitting the vanishing terms in H1 and H2".  Test T + (n+1) e6e9e10 H0 H3 in the ideal (H1, H2).
target = ex(T + (n + 1) * e6 * e9 * e10 * H[0] * H[3])
# Membership must hold with lambda's POLYNOMIAL in c4 (H1 = H2 = 0 with R != 0 forces the 2x2 determinant
# Delta(c4) to vanish, so a certificate with a c4-dependent denominator could fail exactly there; over the
# field Q(n, c4, ...) every quadratic form in R, S lies in (H1, H2), so that test would be empty).
Mh2 = sp.Matrix([[sp.Poly(h, R, S).coeff_monomial(R), sp.Poly(h, R, S).coeff_monomial(S)] for h in H[1:3]])
print('  Delta(c4) = det of (H1, H2) in (R, S) =', fac(Mh2.det()))
for sgn in (1, -1):
    tg = ex(T + sgn * (n + 1) * e6 * e9 * e10 * H[0] * H[3])
    Gb = sp.groebner([H[1], H[2]], R, S, c4, c6, c9, c10, order='grevlex', domain='QQ(n)')
    print(f'  T {"+" if sgn > 0 else "-"} (n+1) e6 e9 e10 H0 H3 in the ideal (H1, H2) of Q(n)[R,S,c4,c6,c9,c10]:',
          sp.simplify(Gb.reduce(tg)[1]) == 0)
# explicit certificate: general solution of target = l1 H1 + l2 H2 (l1, l2 linear in R, S), then fix the
# free coefficient so that the denominator c4(n+6)-2 cancels
a1, a2, a3, a4 = sp.symbols('a1:5')
l1 = a1 * R + a2 * S
l2 = a3 * R + a4 * S
sol = sp.solve(sp.Poly(ex(target - l1 * H[1] - l2 * H[2]), R, S).coeffs(), [a1, a2, a3], dict=True)[0]
L1 = sp.together(l1.subs(sol)); L2 = sp.together(l2.subs(sol))
print('  particular solution denominators:', fac(sp.denom(L1)), '|', fac(sp.denom(L2)))
num1 = sp.numer(L1)
a4v = sp.simplify(-(num1.subs(a4, 0) / sp.diff(num1, a4)).subs(c4, 2 / (n + 6)))
L1 = fac(sp.cancel(L1.subs(a4, a4v))); L2 = fac(sp.cancel(L2.subs(a4, a4v)))
print('  after choosing the free coefficient: denominators', fac(sp.denom(sp.together(L1))), '|', fac(sp.denom(sp.together(L2))))
print('  T + (n+1) e6 e9 e10 H0 H3 == lambda1 H1 + lambda2 H2 (exact):', sp.simplify(ex(target - L1 * H[1] - L2 * H[2])) == 0)
print('  lambda1 =', L1)
print('  lambda2 =', L2)
