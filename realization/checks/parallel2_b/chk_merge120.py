"""Checker B: what happens if the two close level-1 stages 2 and 3 of k120 are merged (not an equivalent method).
Merged stage: row (a_21 or a_31 or their b-weighted mean), column = column 2 + column 3, weight b_2 + b_3."""
import mpmath as mp
from chk_methods import read_tableau, defects, levels

mp.mp.dps = 150
A, b = read_tableau('methods/s25_p9_d9_w33333333_k120.txt')
s = len(b)
print('a21 =', mp.nstr(A[1][0], 12), ' a31 =', mp.nstr(A[2][0], 12), ' b2 =', mp.nstr(b[1], 12), ' b3 =', mp.nstr(b[2], 12),
      ' b2+b3 =', mp.nstr(b[1] + b[2], 12), ' b3*(c3-c2) =', mp.nstr(b[2] * (A[2][0] - A[1][0]), 6))
# columns 2 and 3 in later stages
print('max |a_i2|, |a_i3| over i>3:', mp.nstr(max(abs(A[i][1]) for i in range(3, s)), 4),
      mp.nstr(max(abs(A[i][2]) for i in range(3, s)), 4))
for name, cm in [('c2', A[1][0]), ('c3', A[2][0]), ('mean', (A[1][0] + A[2][0]) / 2)]:
    keep = [0, 1] + list(range(3, s))
    Am = [[A[i][j] for j in keep] for i in keep]
    for r, i in enumerate(keep):
        Am[r][1] = A[i][1] + A[i][2]
    Am[1][0] = cm
    Am[1][1] = mp.mpf(0)
    bm = [b[j] for j in keep]
    bm[1] = b[1] + b[2]
    d = defects(Am, bm, 9)
    print('merged at', name, ': 24 stages, depth', max(levels(Am, 0)) + 1,
          'max defect per order:', [(n, mp.nstr(d[n][1], 3)) for n in d])
