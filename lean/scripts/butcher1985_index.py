"""Check Table 2.1 of Butcher (1985), index layer:  W_m = X_m  by strict lower triangularity and the
stated case hypotheses, and the zero patterns of B, Bbar, Btilde, D, Dbar.

Generic 10-stage tableau: independent symbols a_ij (1 <= j < i <= 10) and c_i (c_1 = 0; no
row-sum relation is needed).  Left vectors are generic with the zero pattern proved in part 1
(B_8 = B_9 = B_10 = 0, optionally B_7 = 0), right vectors generic with D_1 = D_2 = D_3 = 0
(optionally D_4 = 0).  Butcher's 1-based indices.

Run:  python3 butcher1985_index.py  (under a minute).
"""
import sympy as sp
from butcher1985_engine import Op, I, A, C, shift, n

N = 10
a = {(i, j): sp.Symbol(f'a{i}_{j}') for i in range(1, N + 1) for j in range(1, i)}
c = {i: (sp.Integer(0) if i == 1 else sp.Symbol(f'c{i}')) for i in range(1, N + 1)}
b = {i: sp.Symbol(f'b{i}') for i in range(1, N + 1)}
cs = c  # alias


def vec(name, zeros):
    return {i: (sp.Integer(0) if i in zeros else sp.Symbol(f'{name}{i}')) for i in range(1, N + 1)}


def applyA(v):
    return {i: sum((a[(i, j)] * v[j] for j in range(1, i)), sp.Integer(0)) for i in range(1, N + 1)}


def applyC(v):
    return {i: c[i] * v[i] for i in range(1, N + 1)}


def apply_word(w, v):
    for letter in reversed(w):
        v = applyA(v) if letter == 'A' else applyC(v)
    return v


def apply_op(op, v):
    out = {i: sp.Integer(0) for i in range(1, N + 1)}
    for w, coeff in op.d.items():
        # coefficients of shifts are the engine's symbols c4..c10; map them to this tableau's c
        coeff = coeff.subs({sp.Symbol(f'c{k}'): c[k] for k in range(2, N + 1)})
        vw = apply_word(w, v)
        for i in out:
            out[i] += coeff * vw[i]
    return out


def dot(L, v):
    return sp.expand(sum(L[i] * v[i] for i in range(1, N + 1)))


ONES = {i: sp.Integer(1) for i in range(1, N + 1)}
cvec = {i: c[i] for i in range(1, N + 1)}

E = sp.Symbol
c4, c5, c6, c7 = c[4], c[5], c[6], c[7]
a76, a65, a54 = a[(7, 6)], a[(6, 5)], a[(5, 4)]


def sum_a6D(D):
    return sum(a[(6, j)] * D[j] for j in range(1, 6))


def run():
    results = []
    Bg = vec('B', {8, 9, 10})
    Dg = vec('D', {1, 2, 3})
    bg = b
    Bb = vec('Bb', {7, 8, 9, 10})     # Bbar with c7 = 1  (Bbar_7 = 0)
    Bbg = vec('Bb', {8, 9, 10})
    Bt = vec('Bt', {8, 9, 10})       # Btilde
    Db4 = vec('Db', {1, 2, 3, 4})    # Dbar with c4 = 0  (Dbar_4 = 0)
    B, D = Bg, Dg

    def row(m, L, op, R, X, subs=None):
        W = dot(L, apply_op(op, R))
        if subs:
            W = sp.expand(W.subs(subs))
            X = sp.expand(sp.sympify(X).subs(subs))
        ok = sp.expand(W - X) == 0
        results.append((m, ok))
        print(f'row {m:2d}: W = X {"OK" if ok else "FAIL"}' + (f'   (hypotheses {subs})' if subs else ''))

    s45, s67 = {c[5]: c[4]}, {c[7]: c[6]}
    row(1, B, A * A * A, D, B[7] * a76 * a65 * a54 * D[4])
    row(2, B, A * shift(E('c6')) * shift(E('c4')), D,
        sum(B[i] * a[(i, 5)] for i in range(6, 8)) * (c5 - c4) * (c5 - c6) * D[5])
    row(3, B, A * A * shift(E('c4')), D, B[7] * a76 * a65 * (c5 - c4) * D[5])
    row(4, B, A * shift(E('c6')) * A, D, sum(B[i] * a[(i, 5)] for i in range(6, 8)) * (c5 - c6) * a54 * D[4])
    row(5, B, shift(E('c7')) * A * shift(E('c4')), D, B[6] * (c6 - c7) * a65 * (c5 - c4) * D[5])
    row(6, B, shift(E('c7')) * A * A, D, B[6] * (c6 - c7) * a65 * a54 * D[4])
    row(7, B, shift(E('c7')) * shift(E('c5')) * A, D, B[6] * (c6 - c7) * (c6 - c5) * sum_a6D(D))
    row(8, B, A * shift(E('c5')) * A, D, B[7] * a76 * (c6 - c5) * sum_a6D(D))
    h = {**s45, **s67}
    row(9, b, A * A * A * shift(E('c6')) * shift(E('c4')), D, 0, h)
    row(10, B, shift(E('c6')) * shift(E('c4')), D, 0, h)
    row(11, B, shift(E('c6')) * shift(E('c4')) * A * A, cvec, 0, h)
    h = {**s67, a54: 0}
    row(12, B, shift(E('c6')) * A * A * A, cvec, 0, h)
    row(13, b, A * A * A * shift(E('c6')) * A, D, 0, h)
    row(14, B, A * shift(E('c6')) * shift(E('c5')), D, 0, {**s67, D[4]: 0})
    for hh in ({c[6]: c[5], c[7]: c[5], D[4]: 0}, {c[5]: c[4], c[6]: c[4], B[7]: 0}):
        row(15, B, A * shift(E('c5')), D, 0, hh)
        row(16, B, shift(E('c5')) * A, D, 0, hh)
    h = {**s45, a76: 0}
    row(17, B, A * shift(E('c4')) * A * A, cvec, 0, h)
    row(18, b, A * A * A * A * shift(E('c4')), D, 0, h)
    row(19, B, shift(E('c6')) * shift(E('c4')) * A, D, 0, {**s45, B[7]: 0})
    row(20, Bt, A * A * A, D, Bt[7] * a76 * a65 * a54 * D[4])
    row(21, Bt, A * shift(E('c5')) * A, D, Bt[7] * a76 * (c6 - c5) * sum_a6D(D))
    row(22, Bb, A * A, D, Bb[6] * a65 * a54 * D[4])
    row(23, Bb, A * shift(E('c4')), D, Bb[6] * a65 * (c5 - c4) * D[5])
    row(24, B, A * A, Db4, B[7] * a76 * a65 * Db4[5])
    row(25, B, shift(E('c7')) * A, Db4, B[6] * (c6 - c7) * a65 * Db4[5])
    row(26, Bb, shift(E('c5')) * A, D, Bb[6] * (c6 - c5) * sum_a6D(D))
    row(27, B, A * shift(E('c6')), Db4, sum(B[i] * a[(i, 5)] for i in range(6, 8)) * (c5 - c6) * Db4[5])
    row(28, Bb, A, Db4, Bb[6] * a65 * Db4[5])
    # Without the extra hypotheses c7 = 1 / c4 = 0 rows 22-28 acquire further terms; report:
    W22 = dot(Bbg, apply_op(A * A, D))
    print('   (row 22 without c7 = 1: extra terms present:',
          sp.expand(W22 - Bbg[6] * a65 * a54 * D[4]) != 0, ')')

    # ------------------------------------------------------------- zero patterns from definitions
    print()
    print('Zero patterns from the definitions (generic tableau, case hypotheses imposed):')
    bv = b

    def leftvec(op):
        """Row vector b^T op as a dict (computed via e_k: (b^T op)_k = b^T op e_k)."""
        out = {}
        for k in range(1, N + 1):
            ek = {i: sp.Integer(1 if i == k else 0) for i in range(1, N + 1)}
            out[k] = dot(bv, apply_op(op, ek))
        return out

    from butcher1985_engine import BCASES, BBAR, BTIL, DCASES, DBAR
    eng = {sp.Symbol(f'c{k}'): c[k] for k in range(2, N + 1)}
    eng.update({sp.Symbol('b8'): b[8], sp.Symbol('b9'): b[9], sp.Symbol('b10'): b[10],
                sp.Symbol('a32'): a[(3, 2)], sp.Symbol('a98'): a[(9, 8)], sp.Symbol('a109'): a[(10, 9)],
                sp.Symbol('c2'): c[2], sp.Symbol('c3'): c[3]})

    def mapop(op):
        return Op({w: v.subs(eng) for w, v in op.d.items()})

    # case hypotheses as substitutions (solving each equation for one variable)
    hyp = {
        'A': {},
        'B': {b[10]: 0},                                   # b10 a109 = 0 (b10 = 0 branch)
        'C': {c[10]: 1},
        'D': {c[10]: 1, b[9]: 0},                          # b9(1-c9)a98 = 0 (b9 = 0 branch)
        'E': {c[10]: 1, b[8]: (n + 2) * b[9] * (1 - c[9]) * a[(9, 8)] / ((1 - c[8]) * (c[9] - c[8]))},
        'F': {b[9]: (n + 1) * b[10] * a[(10, 9)] / (c[10] - c[9])},
    }
    for name, d in BCASES.items():
        Lv = leftvec(mapop(d['op']))
        z = [sp.simplify(Lv[k].subs(hyp[name])) for k in (8, 9, 10)]
        print(f'case {name}: (B_8, B_9, B_10) =', z)
    # case B, other branch a109 = 0; case D other branches
    Lv = leftvec(mapop(BCASES['B']['op']))
    print('case B (a109 = 0 branch):', [sp.simplify(Lv[k].subs({a[(10, 9)]: 0})) for k in (8, 9, 10)])
    Lv = leftvec(mapop(BCASES['D']['op']))
    print('case D (c9 = 1 branch):', [sp.simplify(Lv[k].subs({c[10]: 1, c[9]: 1})) for k in (8, 9, 10)],
          ' (a98 = 0 branch):', [sp.simplify(Lv[k].subs({c[10]: 1, a[(9, 8)]: 0})) for k in (8, 9, 10)])
    # polynomial form of the E and F hypotheses (no division): B_k is a multiple of the hypothesis
    hE = b[8] * (1 - c[8]) * (c[9] - c[8]) - (n + 2) * b[9] * (1 - c[9]) * a[(9, 8)]
    hF = b[9] * (c[10] - c[9]) - (n + 1) * b[10] * a[(10, 9)]
    for name, hp, base in (('E', hE, {c[10]: 1}), ('F', hF, {})):
        Lv = leftvec(mapop(BCASES[name]['op']))
        for k in (8, 9, 10):
            q, r = sp.div(sp.expand(Lv[k].subs(base)), hp, b[8] if name == 'E' else b[9])
            print(f'   case {name}: B_{k} = ({sp.factor(q)}) * hyp_{name}  + remainder {r}')
    Lv = leftvec(mapop(BTIL['op']))
    for k in (8, 9, 10):
        q, r = sp.div(sp.expand(Lv[k]), hF, b[9])
        print(f'   Btilde_{k} = ({sp.factor(q)}) * hyp_F + remainder {r}')
    print('Btilde under case F:', [sp.simplify(Lv[k].subs(hyp['F'])) for k in (8, 9, 10)])
    Lv = leftvec(mapop(BBAR['op']))
    t1, t2 = sp.Symbol('theta1'), sp.Symbol('theta2')
    print('Bbar_k = b_k (1-c_k)(1-th1-c_k)(1-th2-c_k)/((n+1)(n+2)(n+3)):',
          all(sp.simplify(Lv[k] - b[k] * (1 - c[k]) * (1 - t1 - c[k]) * (1 - t2 - c[k])
                          / ((n + 1) * (n + 2) * (n + 3))) == 0 for k in range(1, N + 1)))
    for dn, dd in DCASES.items():
        Dv = apply_op(mapop(dd['op']), cvec)
        hypd = {'a': {}, 'b': {a[(3, 2)]: 0}, 'c': {a[(3, 2)]: c[3] * (c[3] - c[2]) / (2 * c[2])}}[dn]
        print(f'case {dn}: (D_1, D_2, D_3) =', [sp.simplify(Dv[k].subs(hypd)) for k in (1, 2, 3)])
    Dv = apply_op(mapop(DBAR['op']), cvec)
    p1, p2 = sp.Symbol('phi1'), sp.Symbol('phi2')
    print('Dbar_i = c_i (c_i-phi1)(c_i-phi2)/6:',
          all(sp.simplify(Dv[k] - c[k] * (c[k] - p1) * (c[k] - p2) / 6) == 0 for k in range(1, N + 1)))
    print()
    print('all X rows OK:', all(ok for _, ok in results))


if __name__ == '__main__':
    run()


def extra():
    print()
    print('=== index layer for the case-specific identities')
    B = vec('B', {8, 9, 10}); D = vec('D', {1, 2, 3}); Bb = vec('Bb', {7, 8, 9, 10})
    Bt = vec('Bt', {8, 9, 10}); Db = vec('Db', {1, 2, 3, 4})
    S6 = sum_a6D(D)
    X = {1: B[7] * a76 * a65 * a54 * D[4],
         2: sum(B[i] * a[(i, 5)] for i in (6, 7)) * (c5 - c4) * (c5 - c6) * D[5],
         3: B[7] * a76 * a65 * (c5 - c4) * D[5],
         4: sum(B[i] * a[(i, 5)] for i in (6, 7)) * (c5 - c6) * a54 * D[4],
         5: B[6] * (c6 - c7) * a65 * (c5 - c4) * D[5],
         6: B[6] * (c6 - c7) * a65 * a54 * D[4],
         7: B[6] * (c6 - c7) * (c6 - c5) * S6,
         8: B[7] * a76 * (c6 - c5) * S6,
         20: Bt[7] * a76 * a65 * a54 * D[4], 21: Bt[7] * a76 * (c6 - c5) * S6,
         22: Bb[6] * a65 * a54 * D[4], 23: Bb[6] * a65 * (c5 - c4) * D[5],
         24: B[7] * a76 * a65 * Db[5], 25: B[6] * (c6 - c7) * a65 * Db[5],
         26: Bb[6] * (c6 - c5) * S6, 27: sum(B[i] * a[(i, 5)] for i in (6, 7)) * (c5 - c6) * Db[5],
         28: Bb[6] * a65 * Db[5]}
    for (i, j, k, l, use) in [(1, 2, 3, 4, 'case 0 (3.1)'), (1, 5, 3, 6, 'case 0 (3.2)'), (1, 7, 6, 8, 'case 0 (3.3)'),
                              (8, 20, 1, 21, 'case 9'), (3, 22, 1, 23, 'case 11'), (6, 24, 1, 25, 'case 15'),
                              (1, 26, 8, 22, 'case 16 (6.8)'), (1, 27, 4, 24, 'case 16 (6.9)'), (1, 28, 22, 24, 'case 16 (6.10)')]:
        print(f'X{i} X{j} = X{k} X{l} ({use}):', sp.expand(X[i] * X[j] - X[k] * X[l]) == 0)
    # case 10: B*_j = B6(c7-c6) sum_i B_i a_ij - B7 a76 B_j (c7 - c_j)
    AB = {j: sum((B[i] * a[(i, j)] for i in range(j + 1, N + 1)), sp.Integer(0)) for j in range(1, N + 1)}
    Bs = {j: sp.expand(B[6] * (c7 - c6) * AB[j] - B[7] * a76 * B[j] * (c7 - c[j])) for j in range(1, N + 1)}
    print('case 10: B*_6..B*_10 = 0:', all(Bs[j] == 0 for j in range(6, 11)))
    h = {c[5]: c[4]}
    s1 = dot(Bs, apply_op(shift(sp.Symbol('c4')) * A * A, cvec)).subs(h)
    s2 = dot(Bs, apply_op(shift(sp.Symbol('c4')), D)).subs(h)
    s3 = dot(Bs, apply_op(shift(sp.Symbol('c4')) * A, D)).subs(h)
    print('case 10: the three B* sums vanish when c5 = c4:', all(sp.expand(t) == 0 for t in (s1, s2, s3)))
    c9s, c10s = c[9], c[10]
    eps = lambda op: dot(b, apply_op(op, D))
    f1 = eps((sp.Symbol('c10') * I - C) * A * A * A * shift(sp.Symbol('c4')))
    f2 = eps((sp.Symbol('c10') * I - C) * (sp.Symbol('c9') * I - C) * A * (sp.Symbol('c6') * I - C) * shift(sp.Symbol('c4')))
    f3 = eps((sp.Symbol('c10') * I - C) * (sp.Symbol('c9') * I - C) * A * A * shift(sp.Symbol('c4')))
    f4 = eps((sp.Symbol('c10') * I - C) * A * A * (sp.Symbol('c6') * I - C) * shift(sp.Symbol('c4')))
    print('case 10: F1 F2 - F3 F4 = 0 (index layer, c5 = c4):', sp.expand((f1 * f2 - f3 * f4).subs(h)) == 0)
    # case 12: D*_i = (c5-c4) D5 sum_j a_ij D_j - a54 D4 (c_i - c4) D_i
    AD = applyA(D)
    Ds = {i: sp.expand((c5 - c4) * D[5] * AD[i] - a54 * D[4] * (c[i] - c4) * D[i]) for i in range(1, N + 1)}
    print('case 12: D*_1..D*_5 = 0:', all(Ds[i] == 0 for i in range(1, 6)))
    h12 = {c[7]: c[6]}
    t1 = dot(b, apply_op(A * A * A * (sp.Symbol('c7') * I - C), Ds)).subs(h12)
    t2 = dot(B, apply_op(sp.Symbol('c7') * I - C, Ds)).subs(h12)
    t3 = dot(B, apply_op(A * (sp.Symbol('c7') * I - C), Ds)).subs(h12)
    print('case 12: the three D* sums vanish when c6 = c7:', all(sp.expand(t) == 0 for t in (t1, t2, t3)))
    # case 16: B* generic with zeros at 9, 10; (6.7)
    Bs16 = vec('Bs', {9, 10})
    g = lambda op: dot(Bs16, apply_op(op, D))
    s_ = lambda name: sp.Symbol(name)
    G1 = g(shift(s_('c8')) * A * shift(s_('c5')) * A)
    G2 = g(A * A * A * A)
    G3 = g(shift(s_('c8')) * A * A * A)
    G4 = g(A * A * shift(s_('c5')) * A)
    print('case 16: (6.7) index layer = 0:', sp.expand(G1 * G2 - G3 * G4) == 0)
    # B*_9, B*_10 = 0 in case F
    hF = b[9] * (c[10] - c[9]) - (n + 1) * b[10] * a[(10, 9)]
    Bst = {j: sp.expand((n + 1) * sum((b[i] * a[(i, j)] for i in range(j + 1, N + 1)), sp.Integer(0)) - b[j] * (c[10] - c[j])) for j in (9, 10)}
    print('case 16: B*_10 =', Bst[10], '; B*_9 + hyp_F =', sp.expand(Bst[9] + hF))


extra()
