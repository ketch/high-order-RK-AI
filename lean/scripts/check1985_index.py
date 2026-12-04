"""Independent check of the zero patterns (p. 523-524) and of the index layer of Table 2.1 (X_m)."""
import sympy as sp
from check1985_engine import *

c2, c3, c4, c5, c6, c7, c8, c9, c10 = [c[i] for i in range(2, 11)]
th1, th2, ph1, ph2 = sp.symbols('theta1 theta2 phi1 phi2')


def div_check(expr, h, label):
    """expr is a polynomial multiple of h (or zero)."""
    expr = sp.expand(expr)
    if expr == 0:
        print(f'  {label}: 0')
        return True
    q, r = sp.div(expr, sp.expand(h), *sorted(expr.free_symbols | sp.expand(h).free_symbols, key=str))
    ok = sp.expand(r) == 0
    print(f'  {label}: = ({sp.factor(q)}) * hyp  -> {"OK" if ok else "NOT a multiple"}')
    return ok


print('=== zero patterns from the definitions (generic tableau, c independent of A, c1 = 0) ===')
al = b[9] * (c10 - c9); be = b[10] * a[10, 9]
gam = b[8] * (1 - c8) * (c9 - c8); de = b[9] * (1 - c9) * a[9, 8]
defs = {
    'A': (add(scal(al, Apow(2)), scal(-be, mul(sC(c10), A))), None),
    'B': (mul(A, sC(c8)), be),                                  # hyp: b10 a10,9 = 0
    'C': (add(scal(gam, mul(sC(1), A)), scal(-de, mul(sC(1), sC(c9)))), c10 - 1),
    'D': (mul(sC(1), A), None),                                  # hyps c10 = 1, b9(1-c9)a98 = 0
    'E': (add(scal(n + 2, mul(sC(1), A)), scal(-1, mul(sC(1), sC(c9)))), None),
    'F': (add(scal(n + 1, Apow(2)), scal(-1, mul(sC(c10), A))), None),
}
for k, (L, _) in defs.items():
    v = leftvec(L)
    print('case', k)
    for i in (8, 9, 10):
        e = v[i]
        if k in 'CDE':
            e = sp.expand(e.subs(c10, 1))
        if k == 'B':
            div_check(e, be, f'B_{i} (hyp b10 a10,9)')
        elif k == 'D':
            div_check(e, de, f'B_{i} (c10=1; hyp b9(1-c9)a98)')
        elif k == 'E':
            div_check(e, gam - (n + 2) * de, f'B_{i} (c10=1; hyp b8(1-c8)(c9-c8)-(n+2)b9(1-c9)a98)')
        elif k == 'F':
            div_check(e, al - (n + 1) * be, f'B_{i} (hyp b9(c10-c9)-(n+1)b10a109)')
        else:
            div_check(e, 1, f'B_{i}')
# B-tilde (case F)
Lt = mul(add(scal(n + 1, A), scal(-1, sC(c10))), sC(c8))
v = leftvec(Lt)
print('B-tilde')
for i in (8, 9, 10):
    div_check(v[i], al - (n + 1) * be, f'Bt_{i} (hyp F)')
# B-bar
Lb = mul(sC(1), sC(1 - th1), sC(1 - th2))
v = leftvec(Lb)
print('B-bar: B_i = b_i (1-c_i)(1-th1-c_i)(1-th2-c_i)/const; vanishes when the cubic vanishes at c_i:',
      all(sp.expand(v[i] - b[i] * (1 - c[i]) * (1 - th1 - c[i]) * (1 - th2 - c[i])) == 0 for i in S10))
# D cases
mu_ = c3 * (c3 - c2); nu_ = a[3, 2] * c2
Ddefs = {'a': add(scal(mu_, A), scal(-nu_, Cs(c2))), 'b': A, 'c': add(scal(2, A), scal(-1, Cs(c2)))}
for k, Rop in Ddefs.items():
    dv = apply_op(Rop, c)
    for i in (1, 2, 3):
        e = dv[i]
        if k == 'b':
            print(f'  D-case b: D_{i} =', sp.factor(e), '(hyp a32 c2 = 0)')
        elif k == 'c':
            print(f'  D-case c: D_{i} =', sp.factor(e), '(hyp c3(c3-c2) = 2 a32 c2)')
        else:
            print(f'  D-case a: D_{i} =', sp.factor(e))
dv = apply_op(mul(Cs(ph1), Cs(ph2)), c)
print('  D-bar: 6 D_i = c_i(c_i-ph1)(c_i-ph2):', all(sp.expand(dv[i] - c[i] * (c[i] - ph1) * (c[i] - ph2)) == 0 for i in S10))

print('\n=== index layer of Table 2.1 (B, D symbolic with zero patterns) ===')
Bs = {i: (sp.Symbol(f'B{i}') if i <= 7 else sp.Integer(0)) for i in S10}
Ds = {i: (sp.Symbol(f'D{i}') if i >= 4 else sp.Integer(0)) for i in S10}
Bt = {i: (sp.Symbol(f'Bt{i}') if i <= 7 else sp.Integer(0)) for i in S10}
Bb = {i: (sp.Symbol(f'Bb{i}') if i <= 7 else sp.Integer(0)) for i in S10}
Db = {i: (sp.Symbol(f'Db{i}') if i >= 4 else sp.Integer(0)) for i in S10}
B, D = Bs, Ds
s6D = sum(a[6, j] * D[j] for j in range(1, 6))


def W(left, mid, right):
    return dotv(left, apply_op(mid, right))


def chk(m, val, X, subs=None, label=''):
    d = sp.expand(val - X)
    if subs:
        d = sp.expand(d.subs(subs))
    print(f'row {m:2d} {label}: {"OK" if d == 0 else "FAIL " + str(sp.factor(d))}')
    return d == 0


ok = True
ok &= chk(1, W(B, Apow(3), D), B[7] * a[7, 6] * a[6, 5] * a[5, 4] * D[4])
ok &= chk(2, W(B, mul(A, Cs(c6), Cs(c4)), D), sum(B[i] * a[i, 5] for i in (6, 7)) * (c5 - c4) * (c5 - c6) * D[5])
ok &= chk(3, W(B, mul(A, A, Cs(c4)), D), B[7] * a[7, 6] * a[6, 5] * (c5 - c4) * D[5])
ok &= chk(4, W(B, mul(A, Cs(c6), A), D), sum(B[i] * a[i, 5] for i in (6, 7)) * (c5 - c6) * a[5, 4] * D[4])
ok &= chk(5, W(B, mul(Cs(c7), A, Cs(c4)), D), B[6] * (c6 - c7) * a[6, 5] * (c5 - c4) * D[5])
ok &= chk(6, W(B, mul(Cs(c7), A, A), D), B[6] * (c6 - c7) * a[6, 5] * a[5, 4] * D[4])
ok &= chk(7, W(B, mul(Cs(c7), Cs(c5), A), D), B[6] * (c6 - c7) * (c6 - c5) * s6D)
ok &= chk(8, W(B, mul(A, Cs(c5), A), D), B[7] * a[7, 6] * (c6 - c5) * s6D)
h45_67 = {c5: c4, c7: c6}
ok &= chk(9, W(b, mul(Apow(3), Cs(c6), Cs(c4)), D), 0, h45_67, '(b; c4=c5,c6=c7)')
ok &= chk(10, W(B, mul(Cs(c6), Cs(c4)), D), 0, h45_67)
ok &= chk(11, W(B, mul(Cs(c6), Cs(c4), A, A), c), 0, h45_67, '(right vector c, c1=0)')
h12 = {c7: c6, a[5, 4]: 0}
ok &= chk(12, W(B, mul(Cs(c6), Apow(3)), c), 0, h12, '(c6=c7, a54=0)')
ok &= chk(13, W(b, mul(Apow(3), Cs(c6), A), D), 0, h12, '(b; c6=c7, a54=0)')
ok &= chk(14, W(B, mul(A, Cs(c6), Cs(c5)), D), 0, {c7: c6, D[4]: 0})
for m, left, mid in [(15, B, mul(A, Cs(c5))), (16, B, mul(Cs(c5), A))]:
    ok &= chk(m, W(left, mid, D), 0, {c6: c5, c7: c5, D[4]: 0}, '(c5=c6=c7, D4=0)')
    ok &= chk(m, W(left, mid, D), 0, {c5: c4, c6: c4, B[7]: 0}, '(c4=c5=c6, B7=0)')
h17 = {c5: c4, a[7, 6]: 0}
ok &= chk(17, W(B, mul(A, Cs(c4), A, A), c), 0, h17, '(c4=c5, a76=0)')
ok &= chk(18, W(b, mul(Apow(4), Cs(c4)), D), 0, h17, '(b, A^4; c4=c5, a76=0)')
ok &= chk(19, W(B, mul(Cs(c6), Cs(c4), A), D), 0, {c5: c4, B[7]: 0})
ok &= chk(20, W(Bt, Apow(3), D), Bt[7] * a[7, 6] * a[6, 5] * a[5, 4] * D[4], None, '(B-tilde)')
ok &= chk(21, W(Bt, mul(A, Cs(c5), A), D), Bt[7] * a[7, 6] * (c6 - c5) * s6D, None, '(B-tilde)')
c7one = {Bb[7]: 0}   # B-bar_7 = b7(1-c7)(...) = 0 when c7 = 1
ok &= chk(22, W(Bb, Apow(2), D), Bb[6] * a[6, 5] * a[5, 4] * D[4], c7one, '(c7=1)')
ok &= chk(23, W(Bb, mul(A, Cs(c4)), D), Bb[6] * a[6, 5] * (c5 - c4) * D[5], c7one, '(c7=1)')
c4zero = {Db[4]: 0}  # D-bar_4 = c4(...)/6 = 0 when c4 = 0
ok &= chk(24, W(B, Apow(2), Db), B[7] * a[7, 6] * a[6, 5] * Db[5], c4zero, '(c4=0)')
ok &= chk(25, W(B, mul(Cs(c7), A), Db), B[6] * (c6 - c7) * a[6, 5] * Db[5], c4zero, '(c4=0)')
ok &= chk(26, W(Bb, mul(Cs(c5), A), D), Bb[6] * (c6 - c5) * s6D, c7one, '(c7=1)')
ok &= chk(27, W(B, mul(A, Cs(c6)), Db), sum(B[i] * a[i, 5] for i in (6, 7)) * (c5 - c6) * Db[5], c4zero, '(c4=0)')
ok &= chk(28, W(Bb, A, Db), Bb[6] * a[6, 5] * Db[5], {Bb[7]: 0, Db[4]: 0}, '(c7=1, c4=0)')
print('all index rows OK:', ok)

print('\n--- printed variants ---')
# row 16 with b
for hyp, lab in [({c6: c5, c7: c5, D[4]: 0}, 'c5=c6=c7,D4=0'), ({c5: c4, c6: c4, B[7]: 0}, 'c4=c5=c6,B7=0')]:
    d = sp.expand(W(b, mul(Cs(c5), A), D).subs(hyp))
    print(f'row 16 printed with b under ({lab}):', 'zero' if d == 0 else 'NONZERO, e.g. terms ' + str(list(sp.Add.make_args(d))[:3]))
# row 18 printed with three A's
d = sp.expand(W(b, mul(Apow(3), Cs(c4)), D).subs(h17))
print('row 18 printed (A^3) under c4=c5, a76=0:', 'zero' if d == 0 else 'NONZERO')
