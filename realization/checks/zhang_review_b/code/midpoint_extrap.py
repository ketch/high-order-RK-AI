"""Build the unsmoothed explicit-midpoint extrapolation tableau (Euler start, levels n = 1,3,..,p for odd p, n = 2,4,..,p
for even p, Lagrange weights in z = 1/n^2 for evaluation at 0) from the description in Zhang's
research/paid-midpoint-extrapolation/PAID-MIDPOINT-EXTRAPOLATION.md; own code.

usage: python3 midpoint_extrap.py P OUTFILE
Stage 1 = f(y); for each level n, stages Y_{n,1..n-1} (n-1 stages). Y_{n,j}: coefficient 1/n on stage 1 if j is odd,
2/n on the level's stage k (1 <= k < j, k = j-1 mod 2). Output row = sum_i lambda_i * row(Y_{n_i, n_i}).
"""
import sys
from fractions import Fraction


def build(p):
    r = (p + 1) // 2
    levels = [2 * i for i in range(1, r + 1)] if p % 2 == 0 else [2 * i - 1 for i in range(1, r + 1)]
    z = [Fraction(1, n * n) for n in levels]
    lam = []
    for i in range(r):
        L = Fraction(1)
        for j in range(r):
            if j != i:
                L *= (0 - z[j]) / (z[i] - z[j])
        lam.append(L)
    rows = [dict()]  # stage 1: explicit, empty row
    outrow = {}
    for n, L in zip(levels, lam):
        idx = {0: 0}  # level-local stage k -> global stage index (0-based); k = 0 is the shared stage

        def row_of(j):
            row = {}
            if j % 2 == 1:
                row[0] = Fraction(1, n)
            for k in range(1, j):
                if k % 2 == (j - 1) % 2:
                    row[idx[k]] = row.get(idx[k], 0) + Fraction(2, n)
            return row

        for j in range(1, n):
            rows.append(row_of(j))
            idx[j] = len(rows) - 1
        for k, v in row_of(n).items():
            outrow[k] = outrow.get(k, 0) + L * v
    s = len(rows)
    return s, rows, outrow, levels, lam


if __name__ == '__main__':
    p = int(sys.argv[1])
    s, rows, outrow, levels, lam = build(p)
    with open(sys.argv[2], 'w') as f:
        f.write('# midpoint extrapolation, order %d target, levels %s, lambda = %s; %d stages (1 + floor(p^2/4) = %d)\n' % (
            p, levels, [str(x) for x in lam], s, 1 + p * p // 4))
        f.write('# built by realization/checks/zhang_review_b/code/midpoint_extrap.py (exact rationals)\n')
        for i, row in enumerate(rows):
            for j, v in sorted(row.items()):
                if v != 0:
                    f.write('a %d %d %s\n' % (i + 1, j + 1, v))
        for i in range(s):
            f.write('b %d %s\n' % (i + 1, outrow.get(i, 0)))
    print('p = %d: levels %s, stages %d, 1 + floor(p^2/4) = %d, sum lambda = %s' % (p, levels, s, 1 + p * p // 4, sum(lam)))
