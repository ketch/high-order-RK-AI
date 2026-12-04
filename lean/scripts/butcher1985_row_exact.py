"""End-to-end exact rational check of Table 2.1 rows 1 and 2 (Butcher 1985), case A x case a.

Random rational 10-stage explicit tableau with c = A 1 (fixed seed).  Checks, with Fractions only:
 (i)   index layer:   W_m (nested sums with B, D from their definitions) == X_m  (row 1; row 2 with
                      the X_m formula, which needs no hypothesis);
 (ii)  expansion:     W_m == sum_w coeff_w * (b^T w c)  computed from the tableau;
 (iii) moment layer:  sum_w coeff_w * rhs_(1.3)(w; n) == Y_m(n)  for n = 0..5, with P, Q, R, S, u_k
                      evaluated from the same tableau.
Together: any tableau satisfying (1.3) has W_m = Y_m.   Run: python3 butcher1985_row_exact.py
"""
import random
from fractions import Fraction as Fr
from math import factorial
from butcher1985_engine import BCASES, DCASES, A, C, I, shift
import sympy as sp

random.seed(1985)
N = 10
a = {(i, j): Fr(random.randint(-9, 9), random.randint(1, 9)) for i in range(1, N + 1) for j in range(1, i)}
b = {i: Fr(random.randint(-9, 9), random.randint(1, 9)) for i in range(1, N + 1)}
c = {i: sum((a[(i, j)] for j in range(1, i)), Fr(0)) for i in range(1, N + 1)}
mulA = lambda v: {i: sum((a[(i, j)] * v[j] for j in range(1, i)), Fr(0)) for i in range(1, N + 1)}
mulC = lambda v: {i: c[i] * v[i] for i in v}
dot = lambda x, y: sum(x[i] * y[i] for i in range(1, N + 1))

# definitions, case A and case a (p. 522-523), as explicit sums
Bk = {k: b[9] * (c[10] - c[9]) * sum(b[i] * a[(i, j)] * a[(j, k)] for i in range(1, N + 1) for j in range(1, i) if k < j)
      - b[10] * a[(10, 9)] * sum(b[j] * (c[10] - c[j]) * a[(j, k)] for j in range(k + 1, N + 1)) for k in range(1, N + 1)}
Dk = {i: c[3] * (c[3] - c[2]) * sum((a[(i, j)] * c[j] for j in range(1, i)), Fr(0)) - a[(3, 2)] * c[2] * c[i] * (c[i] - c[2])
      for i in range(1, N + 1)}
assert Bk[8] == Bk[9] == Bk[10] == 0 and Dk[1] == Dk[2] == Dk[3] == 0
print('hypotheses of case A, a:', b[10] * a[(10, 9)] * (1 - c[10]) != 0,
      all(b[9] * (c[10] - c[9]) != (nn + 1) * b[10] * a[(10, 9)] for nn in range(6)), a[(3, 2)] * c[2] != 0, c[3] * (c[3] - c[2]) != 2 * a[(3, 2)] * c[2])

W1 = sum(Bk[i] * a[(i, j)] * a[(j, k)] * a[(k, l)] * Dk[l] for i in range(1, 11) for j in range(1, i) for k in range(1, j) for l in range(1, k))
X1 = Bk[7] * a[(7, 6)] * a[(6, 5)] * a[(5, 4)] * Dk[4]
W2 = sum(Bk[i] * a[(i, j)] * (c[j] - c[6]) * (c[j] - c[4]) * Dk[j] for i in range(1, 11) for j in range(1, i))
X2 = sum(Bk[i] * a[(i, 5)] for i in (6, 7)) * (c[5] - c[4]) * (c[5] - c[6]) * Dk[5]
print('(i)  W1 == X1:', W1 == X1, '  W2 == X2:', W2 == X2)

subs = {sp.Symbol(f'c{k}'): sp.Rational(c[k].numerator, c[k].denominator) for k in range(2, 11)}
subs.update({sp.Symbol('b8'): b[8], sp.Symbol('b9'): b[9], sp.Symbol('b10'): b[10], sp.Symbol('a32'): a[(3, 2)],
             sp.Symbol('a98'): a[(9, 8)], sp.Symbol('a109'): a[(10, 9)]})
subs = {k: sp.Rational(v.numerator, v.denominator) if isinstance(v, Fr) else v for k, v in subs.items()}


def word_value(w):
    v = dict(c)
    for letter in reversed(w):
        v = mulA(v) if letter == 'A' else mulC(v)
    return dot(b, v)


def rhs(w, nn):
    m = len(w) + 2
    z = 1
    for pos, letter in enumerate(reversed(w)):
        if letter == 'C':
            z *= pos + 2
    return Fr(z, factorial(nn + m))


B, D = BCASES['A'], DCASES['a']
for m, mid, W in ((1, A * A * A, W1), (2, A * shift(sp.Symbol('c6')) * shift(sp.Symbol('c4')), W2)):
    op = B['op'] * mid * D['op']
    coeffs = {w: Fr(str(sp.nsimplify(cf.subs(subs)))) for w, cf in op.d.items()}
    expanded = sum(cf * word_value(w) for w, cf in coeffs.items())
    print(f'(ii) row {m}: W == sum coeff_w b^T w c:', expanded == W, f' ({len(coeffs)} words, max length {max(map(len, coeffs))})')
    Pv, Qv = (Fr(str(sp.nsimplify(B[x].subs(subs).subs(sp.Symbol("n"), 0)))) for x in ('P', 'Q'))
    Rv, Sv = (Fr(str(sp.nsimplify(D[x].subs(subs)))) for x in ('R', 'S'))
    ok = True
    for nn in range(6):
        Pn = Fr(str(sp.nsimplify(B['P'].subs(subs).subs(sp.Symbol('n'), nn))))
        Qn = Fr(str(sp.nsimplify(B['Q'].subs(subs).subs(sp.Symbol('n'), nn))))
        u = lambda k: Pn / factorial(8 - k + nn) + Qn / factorial(7 - k + nn)
        lhs = sum(Fr(str(sp.nsimplify(op.d[w].subs(subs).subs(sp.Symbol('n'), nn)))) * rhs(w, nn) for w in op.d)
        c4_, c6_ = c[4], c[6]
        Y = (u(0) * Rv + u(1) * Sv) if m == 1 else ((12 * u(0) * Rv + 6 * u(1) * Sv) - (c4_ + c6_) * (3 * u(1) * Rv + 2 * u(2) * Sv)
                                                    + c4_ * c6_ * (u(2) * Rv + u(3) * Sv))
        ok &= (lhs == Y)
    print(f'(iii) row {m}: sum coeff_w rhs(w;n) == Y_{m}(n) for n = 0..5:', ok)
