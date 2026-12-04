"""Second checker: case 16 of Butcher (1985), pp. 538-540, including (6.7)-(6.11).
Case 16: PQ = 0, RS = 0."""
import sympy as sp
import check1985_engine as E
from check1985b_common import *

Y = Ytable()
SUB = [('P!=0,R!=0', {Q: 0, S: 0}), ('P!=0,S!=0', {Q: 0, R: 0}), ('Q!=0,R!=0', {P: 0, S: 0}), ('Q!=0,S!=0', {P: 0, R: 0})]

print('=== 16.0 M-form and the three branches ===')
for lab, z in SUB:
    m31 = fac(ex((Y[1] * Y[2] - Y[3] * Y[4]).subs(z)))
    m32 = fac(ex((Y[1] * Y[5] - Y[3] * Y[6]).subs(z)))
    m33 = fac(ex((Y[1] * Y[7] - Y[6] * Y[8]).subs(z)))
    print(f'  {lab}: (3.1),(3.2),(3.3) = {m31} | {m32} | {m33}')
    print(f'     Y3 at c4=c5=0: {fac(Y[3].subs(z).subs({c4: 0, c5: 0}))};  Y6 at c6=c7=1: {fac(Y[6].subs(z).subs({c6: 1, c7: 1}))}')

print('\n=== 16.1 (6.7), index layer (case F hypothesis b9(c10-c9) = (n+1) b10 a10,9) ===')
bv = E.b
Bst = {j: sp.expand((n + 1) * sum(bv[i] * E.a[i, j] for i in E.S10 if i > j) - bv[j] * (E.c[10] - E.c[j])) for j in E.S10}
hypF = bv[9] * (E.c[10] - E.c[9]) - (n + 1) * bv[10] * E.a[10, 9]
print('  B*_9 + hypF =', sp.expand(Bst[9] + hypF), ';  B*_10 =', Bst[10])
Bg = {i: (sp.Symbol(f'Bs{i}') if i <= 8 else sp.Integer(0)) for i in E.S10}  # B*_9 = B*_10 = 0
Dv = {i: (sp.Symbol(f'D{i}') if i >= 4 else sp.Integer(0)) for i in E.S10}
def lv(op):
    v = E.apply_op(op, Dv)
    return sp.expand(sum(Bg[i] * v[i] for i in E.S10))
G_ops = [mul(Cs(c8), A, Cs(c5), A), Apow(4), mul(Cs(c8), Apow(3)), mul(Apow(2), Cs(c5), A)]
Gi = [lv(o) for o in G_ops]
for k, g in enumerate(Gi):
    print(f'  index G{k+1} =', fac(g))
print('  index G1*G2 - G3*G4 =', sp.expand(Gi[0] * Gi[1] - Gi[2] * Gi[3]))

print('\n=== 16.2 (6.7), moment layer: B*^T = b^T((n+1)A - (c10 - C)), D-cases b (K=n), c (K=n-1) ===')
Lst = add(scal(n + 1, A), scal(-1, sC(c10)))
for dk in ['b', 'c']:
    Dop, R0, S0 = Dcases()[dk]
    shift = 0 if dk == 'b' else 1
    f = lambda j: (sp.prod([n + k for k in range(j - shift + 1, 9)]) if j - shift <= 8 else None)  # (n+8)!/(K+j)!
    ops = [mul(Lst, o, Dop) for o in G_ops]
    G = [evaluate(o) for o in ops]
    val = ex(G[0] * G[1] - G[2] * G[3])
    claim = c5 * (1 - c10) ** 2 * (1 - c8) * (R0 + S0) ** 2 * f(6) * f(7)
    print(f'  D-case {dk}: (6.7) value == c5(1-c10)^2(1-c8)(R+S)^2/((K+6)!(K+7)!) (scaled): {same(val, claim)};'
          f' max word length {max(maxlen(o) for o in ops)}')
    RS_ = R0 + S0
    pr = [(1 - c10) * RS_ * ((n + 1) * (n + 3) * f(7) - (n + 1) * f(6) * (1 - c5) - (n + 2) * f(6) * (1 - c8) + f(5) * (1 - c8)),
          (1 - c10) * RS_ * f(7),
          (1 - c10) * RS_ * ((n + 1) * f(7) - (1 - c8) * f(6)),
          (1 - c10) * RS_ * ((n + 3) * f(7) - (1 - c5) * f(6))]
    print(f'     the four printed factors (p. 539) match the computed sums: {[same(G[k], pr[k]) for k in range(4)]}')
    print(f'     computed/printed for factors 3, 4: {[fac(sp.cancel(G[k] / pr[k])) for k in (2, 3)]}')
    pr1c = (1 - c10) * RS_ * ((n + 1) * (n + 3) * f(7) - (n + 1) * f(6) * (1 - c5) - (n + 2) * f(6) * (1 - c8) + f(5) * (1 - c8) * (1 - c5))
    print(f'     factor 1 with (1-c8)(1-c5)/(K+5)! as last term matches: {same(G[0], pr1c)};'
          f' printed product (as printed) equals the printed final value: {same(pr[0] * pr[1] - pr[2] * pr[3], claim)}')

print('\n=== 16.3 index layer of X1X26 = X8X22, X1X27 = X4X24, X1X28 = X22X24 (c7 = 1, c4 = 0) ===')
Bv = {i: (sp.Symbol(f'B{i}') if i <= 7 else sp.Integer(0)) for i in E.S10}
Bb = {i: (sp.Symbol(f'Bb{i}') if i <= 6 else sp.Integer(0)) for i in E.S10}     # Bbar_7 = 0 (c7 = 1)
Db = {i: (sp.Symbol(f'Db{i}') if i >= 5 else sp.Integer(0)) for i in E.S10}     # Dbar_4 = 0 (c4 = 0)
def w(left, op, right):
    v = E.apply_op(op, right)
    return sp.expand(sum(left[i] * v[i] for i in E.S10))
W = {1: w(Bv, Apow(3), Dv), 4: w(Bv, mul(A, Cs(c6), A), Dv), 8: w(Bv, mul(A, Cs(c5), A), Dv), 22: w(Bb, Apow(2), Dv),
     24: w(Bv, Apow(2), Db), 26: w(Bb, mul(Cs(c5), A), Dv), 27: w(Bv, mul(A, Cs(c6)), Db), 28: w(Bb, A, Db)}
print('  W1W26-W8W22, W1W27-W4W24, W1W28-W22W24 =',
      [sp.expand(W[1] * W[26] - W[8] * W[22]), sp.expand(W[1] * W[27] - W[4] * W[24]), sp.expand(W[1] * W[28] - W[22] * W[24])])

print('\n=== 16.4 (6.8)-(6.11) in the four subcases (c4 = 0, c7 = 1) ===')
bars = {Pb, Qb, Rb, Sb}
def core(e):
    cst, fl = sp.factor_list(e)
    keep = sp.Mul(*[f_ ** m_ for f_, m_ in fl if f_.free_symbols & bars])
    drop = [f_ ** m_ for f_, m_ in fl if not (f_.free_symbols & bars)]
    return keep, cst, drop
p68 = {'P!=0,R!=0': Pb + 2 * (n + 7) * Qb, 'P!=0,S!=0': Pb + 2 * (n + 6) * Qb,
       'Q!=0,R!=0': 1 - (n + 7) * (n + 8) * Qb, 'Q!=0,S!=0': 1 - (n + 6) * (n + 7) * Qb}
p69 = {'P!=0,R!=0': Rb + 2 * (n + 7) * Sb, 'P!=0,S!=0': 1 - (n + 7) * (n + 8) * Sb,
       'Q!=0,R!=0': Rb + 2 * (n + 6) * Sb, 'Q!=0,S!=0': 1 - (n + 6) * (n + 7) * Sb}
def p610(k3):  # printed (6.10) with off-diagonal coefficient k3 (printed: 3)
    return {'P!=0,R!=0': Pb * Rb + 2 * (n + 7) * (Pb * Sb + Qb * Rb) + 2 * (n + 7) * (2 * n + 13) * Qb * Sb,
            'P!=0,S!=0': Pb - (n + 7) * (n + 8) * Pb * Sb + 2 * (n + 7) * Qb - k3 * (n + 6) * (n + 7) * (n + 8) * Qb * Sb,
            'Q!=0,R!=0': Rb - (n + 7) * (n + 8) * Qb * Rb + 2 * (n + 7) * Sb - k3 * (n + 6) * (n + 7) * (n + 8) * Qb * Sb,
            'Q!=0,S!=0': 1 - (n + 7) * (n + 8) * (Qb + Sb) + (n + 6) * (n + 7) ** 2 * (n + 8) * Qb * Sb}
p611 = {'P!=0,R!=0': 2 * (n + 7) * Qb * Sb, 'P!=0,S!=0': (n + 4) * (n + 7) * (n + 8) * Qb * Sb,
        'Q!=0,R!=0': (n + 4) * (n + 7) * (n + 8) * Qb * Sb, 'Q!=0,S!=0': 2 * (n + 7) * Qb}
# Butcher's multipliers (p. 540)
mult = {'P!=0,R!=0': ('(6.8)*(6.9)', lambda e8, e9: e8 * e9),
        'P!=0,S!=0': ('(6.9)*(Pb+2(n+7)Qb)', lambda e8, e9: e9 * (Pb + 2 * (n + 7) * Qb)),
        'Q!=0,R!=0': ('(6.8)*(Rb+2(n+7)Sb)', lambda e8, e9: e8 * (Rb + 2 * (n + 7) * Sb)),
        'Q!=0,S!=0': ('(6.8)*(1-(n+7)(n+8)Sb)', lambda e8, e9: e8 * (1 - (n + 7) * (n + 8) * Sb))}
for lab, z in SUB:
    Yz = {m: ex(v.subs(z).subs({c4: 0, c7: 1})) for m, v in Y.items()}
    E1 = fac(ex(Yz[1] * Yz[26] - Yz[8] * Yz[22]))
    E2 = fac(ex(Yz[1] * Yz[27] - Yz[4] * Yz[24]))
    E3 = fac(ex(Yz[1] * Yz[28] - Yz[22] * Yz[24]))
    k1, cs1, d1 = core(E1); k2, cs2, d2 = core(E2); k3, cs3, d3 = core(E3)
    print(f'  {lab}:')
    print(f'    Y1Y26-Y8Y22 = {cs1} * {d1} * [{k1}];  / printed (6.8) = {fac(sp.cancel(k1 / p68[lab]))}')
    print(f'    Y1Y27-Y4Y24 = {cs2} * {d2} * [{k2}];  / printed (6.9) = {fac(sp.cancel(k2 / p69[lab]))}')
    r3 = sp.cancel(k3 / p610(3)[lab]); r2 = sp.cancel(k3 / p610(2)[lab])
    print(f'    Y1Y28-Y22Y24 = {cs3} * {d3} * [{k3}]')
    print(f'       / printed (6.10) = {fac(r3)}   (constant: {not r3.free_symbols & bars});  / (6.10) with 2 in place of 3 = {fac(r2)}')
    # removed factors must be nonzero: report them
    # blueprint's step: solve (6.8) for Pb (or Qb), (6.9) for Rb (or Sb), substitute in the computed (6.10)
    e8, e9 = k1, k2
    v8 = Pb if sp.degree(e8, Pb) == 1 else Qb
    v9 = Rb if sp.degree(e9, Rb) == 1 else Sb
    s8 = sp.solve(e8, v8)[0]; s9 = sp.solve(e9, v9)[0]
    res = fac(sp.together(k3.subs({v8: s8, v9: s9})))
    print(f'    blueprint substitution: {v8} = {s8}, {v9} = {s9}  =>  (6.10) becomes {res}')
    # Butcher's printed step for (6.11)
    name, mf = mult[lab]
    for which, e10 in [('computed', k3 / fac(r2) if not (r2.free_symbols & bars) else None), ('printed', p610(3)[lab])]:
        if e10 is None:
            continue
        val = fac(ex(mf(p68[lab], p69[lab]) - e10))
        print(f'    {name} - ({which} 6.10) = {val};  printed (6.11): {p611[lab]}')
