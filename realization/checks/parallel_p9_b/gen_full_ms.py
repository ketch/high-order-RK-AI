"""Checker B: msolve input for linear order p in the FULL tableau formulation (not the c-free form of p9/gen_ms.py).

Stages 0..s-1, stage 0 alone on level 0, widths n_1..n_L on levels 1..L. Unknowns: a_i_j for level(j) < level(i)
(column 0 included) and b_0..b_{s-1}. Nodes c_i = sum_j a_ij are substituted (polynomials). Equations:
den*(b W 1) - num = 0 for the empty word and each word W = W'C with |W'| <= p-2, where num/den = int_0^1 (W applied to 1).
Written fully expanded with sympy, coefficients reduced mod P; asserts that no parenthesis is written.
Usage: python3 gen_full_ms.py p widths P out.ms
"""
import sys
from fractions import Fraction
import sympy as sp

p = int(sys.argv[1]); widths = [int(x) for x in sys.argv[2].split(',')]; P = int(sys.argv[3]); out = sys.argv[4]
lev = [0] + [k + 1 for k, n in enumerate(widths) for _ in range(n)]; s = len(lev)
apos = [(i, j) for i in range(s) for j in range(s) if lev[j] < lev[i]]
a = {(i, j): sp.Symbol(f'a{i}_{j}') for i, j in apos}; b = [sp.Symbol(f'b{i}') for i in range(s)]
names = [str(b[i]) for i in range(s)] + [str(a[q]) for q in apos]
A = sp.zeros(s, s)
for q in apos:
    A[q] = a[q]
c = [sum(A[i, j] for j in range(s)) for i in range(s)]
# words acting on 1; tau = kap/(deg+1) with W applied to 1 = kap t^deg
eqs = []
cols = [(sp.Matrix([1] * s), Fraction(1), 0, 'e')]   # (column, kap, deg, first letter applied)
frontier = cols
for l in range(1, p):
    new = []
    for col, kap, deg, fl in frontier:
        new.append((sp.Matrix([sp.expand(c[i] * col[i]) for i in range(s)]), kap, deg + 1, 'C' if fl == 'e' else fl))
        new.append((sp.Matrix([sp.expand(x) for x in A * col]), kap / (deg + 1), deg + 1, 'A' if fl == 'e' else fl))
    cols += new; frontier = new
for col, kap, deg, fl in cols:
    if fl == 'A':
        continue
    tau = kap / (deg + 1)
    poly = sp.Poly(sp.expand(tau.denominator * sum(b[i] * col[i] for i in range(s)) - tau.numerator),
                   *[sp.Symbol(n) for n in names])
    terms = []
    for mon, coef in poly.terms():
        cf = int(coef) % P
        if cf == 0:
            continue
        m = '*'.join(n if e == 1 else f'{n}^{e}' for n, e in zip(names, mon) if e > 0)
        terms.append(f'{cf}*{m}' if m else f'{cf}')
    if terms:
        eqs.append('+'.join(terms))
assert len(eqs) <= 2 ** (p - 1)
txt = ','.join(names) + '\n' + str(P) + '\n' + ',\n'.join(eqs) + '\n'
assert '(' not in txt and ')' not in txt
open(out, 'w').write(txt)
print(f'{out}: {len(names)} unknowns, {len(eqs)} equations')
