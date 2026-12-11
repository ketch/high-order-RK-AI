"""Singular values of the Jacobian written by rank16.jl (checker B, explicit33): whole matrix and the blocks of the T stages.
Rows in the order of fp6.jl: T_6 (12 residuals), T_5 (10), T_4 (8), T_3 (6), T_2 (4), T_1 (1).
Usage: python3 svd_rank.py JAC.txt"""
import sys
from mpmath import mp, mpf, nstr
mp.dps = 170
L = open(sys.argv[1]).read().split('\n'); m, n = map(int, L[0].split())
J = [[mpf(x) for x in L[1 + i].split()] for i in range(m)]; assert all(len(r) == n for r in J)
def sv(rows):
    return sorted(mp.svd_r(mp.matrix(rows), compute_uv=False), reverse=True)
def show(name, rows):
    s = sv(rows); big = [x for x in s if x > mpf(10)**-40 * s[0]]
    gap = s[len(big)] if len(big) < len(s) else None
    print('%-28s %2d rows: numerical rank %2d (cut 1e-40 relative); singular values %s .. %s; next %s' % (name, len(rows), len(big),
          nstr(s[0], 3), nstr(big[-1], 3), nstr(gap, 3) if gap is not None else '-'))
    return s
s = show('all 41 equations', J)
print('   all singular values:', ' '.join(nstr(x, 3) for x in s))
blocks = [('T_6', 12), ('T_5', 10), ('T_4', 8), ('T_3', 6), ('T_2', 4), ('T_1', 1)]; i = 0
for name, k in blocks:
    show('block ' + name, J[i:i + k]); show('cumulative through ' + name, J[:i + k]); i += k
assert i == m
