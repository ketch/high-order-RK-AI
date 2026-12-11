"""Merge stages 2 and 3 of s25_p9_d9_w33333333_k135.txt (identical rows): the stage values coincide for every ODE, so
the method with stage 3 removed, b_2 := b_2 + b_3 and a_i2 := a_i2 + a_i3 is equivalent. Writes the 24-stage file
(values as decimal strings, sums formed exactly with Fraction) and prints the data needed to judge it."""
import sys
from fractions import Fraction
src, dst = sys.argv[1], sys.argv[2]
A = {}; b = {}
for l in open(src):
    w = l.split()
    if not w or w[0].startswith('#'): continue
    if w[0] == 'a': A[(int(w[1]), int(w[2]))] = Fraction(w[3])
    else: b[int(w[1])] = Fraction(w[2])
s = len(b)
row2 = {j: v for (i, j), v in A.items() if i == 2}; row3 = {j: v for (i, j), v in A.items() if i == 3}
print('row 2 == row 3 exactly:', row2 == row3, row2 == {1: row2[1]})
print('b2 + b3 =', float(b[2] + b[3]))
col = {i: A.get((i, 2), 0) + A.get((i, 3), 0) for i in range(4, s + 1)}
print('max |a_i2 + a_i3| over i:', float(max(abs(v) for v in col.values())), ' min:', float(min(abs(v) for v in col.values())))
print('max |a_i2|, |a_i3|:', float(max(abs(A.get((i, 2), 0)) for i in range(4, s + 1))), float(max(abs(A.get((i, 3), 0)) for i in range(4, s + 1))))
for k in (4, 5):
    print(f'b_{k} = {float(b[k]):.2e}; max |a_i{k}| = {float(max(abs(A.get((i, k), 0)) for i in range(k + 1, s + 1))):.3g}')
from mpmath import mp, mpf, nstr
mp.dps = 90
dec = lambda v: nstr(mpf(v.numerator) / v.denominator, 75, min_fixed=0, max_fixed=0) if v != 0 else '0'
new = lambda i: i if i < 3 else i - 1
out = open(dst, 'w')
out.write(f"# explicit RK, {s-1} stages, classical order 9: s25_p9_d9_w33333333_k135.txt with stages 2 and 3 merged "
          "(b_2 := b_2 + b_3, a_i2 := a_i2 + a_i3; checker A, merge_k135.py)\n")
for (i, j), v in sorted(A.items()):
    if i == 3 or j == 3: continue
    if j == 2: v = A.get((i, 2), 0) + A.get((i, 3), 0) if i > 3 else v
    out.write(f"a {new(i)} {new(j)} {dec(v)}\n")
for i in range(1, s + 1):
    if i == 3: continue
    out.write(f"b {new(i)} {dec(b[2] + b[3] if i == 2 else b[i])}\n")
out.close()
