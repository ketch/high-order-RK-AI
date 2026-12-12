"""Checker B, round 6: recompute the pole-bound arithmetic of cgpt/order14-24/bb/round6 (README table, degrees.md).

Own code (sympy only). Inputs are the degrees stated by ChatGPT; deg H and deg_a U are checked separately
against the identity files (identity_degrees.py).
"""
import sympy as s
from math import ceil

a, b, M, Z, G, H = s.symbols('a b M Z G H')

# degrees.md: classes A = h_3(a,a,a,b), B = h_4(b,b,a) (complete homogeneous polynomials)
def h(k, vars_):
    """complete homogeneous symmetric polynomial of degree k"""
    from itertools import combinations_with_replacement
    return s.expand(sum(s.Mul(*c) for c in combinations_with_replacement(vars_, k)))

A = h(3, [a, a, a, b])
B = h(4, [b, b, a])
A_stated = 10*a**3 + 6*a**2*b + 3*a*b**2 + b**3
B_stated = 5*b**4 + 4*a*b**3 + 3*a**2*b**2 + 2*a**3*b + a**4
assert s.expand(A - A_stated) == 0 and s.expand(B - B_stated) == 0
cf = lambda v: s.Poly(s.expand(v), a, b).coeff_monomial(a**3 * b**5)
c45, c85 = cf(a*A*B), cf(b*A*B)
print('coefficients of a^3 b^5 in aAB, bAB:', c45, c85)
assert (c45, c85) == (45, 85)
mult = 3 * (4*c45 + 2*c85)
print('trace multiplier 3(4*45+2*85) =', mult)
assert mult == 1050

# five-moment surface and IIb graph bound
surf = 24 - 3 - 1 - 8
print('moving self-intersection bound 24-3-1-8 =', surf)
assert surf == 12
pIIb = s.expand((M + 3*G) * sum((M + Z)**i * H**(4 - i) for i in range(5)))
coefM2Z = s.Poly(pIIb, M, Z).coeff_monomial(M**2 * Z)
print('coefficient of M^2 Z in (M+3G) sum (M+Z)^i H^(4-i):', s.factor(coefM2Z))
assert s.expand(coefM2Z - (2*H**2 + 9*G*H)) == 0
iib_open = 2*12 + 9*7
print('IIb opening degree bound 2*12+9*7 =', iib_open)

rows = {'Ib': 12, 'IIa': 12, 'IIb': iib_open}
for st, d in rows.items():
    print(f'{st}: opening degree {d}, deg f <= {45*d}, deg u <= {85*d}, trace zeros <= {mult*d}')
assert mult * 12 == 12600 and mult * 87 == 91350 and 45*12 == 540 and 85*12 == 1020 and 45*87 == 3915 and 85*87 == 7395

# weaker intrinsic bound 9 p0 with p0 <= 2 d_f + d_z
w1 = 9 * (2*1062 + 522)
w2 = 9 * (2*24789 + 18633)
print('9(2*1062+522) =', w1, ' 9(2*24789+18633) =', w2)
assert (w1, w2) == (23814, 613899)

# residual bound 12600 + 54 max(deg_a U, deg H + 90) + 90*53 and sufficient fibres (54 zeros each)
table = {'Ib': (2409, 2501, 152424, 2823, 152442), 'IIa': (2341, 2433, 148752, 2755, 148770)}
for st, (dH, dU, rb, nf, zz) in table.items():
    for trace_bound, label in ((12600, 'lines'), (w1, '9 p0')):
        r = trace_bound + 54 * max(dU, dH + 90) + 90 * 53
        n = r // 54 + 1          # least n with 54 n > r
        print(f'{st} ({label}): deg H {dH}, deg_a U {dU}: residual bound {r}, least accepted fibres {n}, zeros {54*n}')
        if label == 'lines':
            assert (r, n, 54*n) == (rb, nf, zz), (st, r, n)
        else:
            assert n == {'Ib': 3031, 'IIa': 2963}[st]
print('all stated numbers reproduced')
