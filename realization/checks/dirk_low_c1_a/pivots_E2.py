"""Pivots of E_2 = span{1, c, c^2, Ac} and of F_2 for stored methods (stage where the rank of the leading rows grows).
usage: python3 pivots_E2.py FILE s"""
import sys
import mpmath as mp
from check_methods import read
mp.mp.dps = 80


def rank(rows, tol=mp.mpf('1e-30')):
    if not rows:
        return 0
    sv = mp.svd_r(mp.matrix(rows), compute_uv=False)
    return sum(1 for x in sv if x > tol)


fn, s = sys.argv[1], int(sys.argv[2])
A, b = read(fn, s)
c = [sum(A[i]) for i in range(s)]
Ac = [sum(A[i][j] * c[j] for j in range(s)) for i in range(s)]
E = [[1, c[i], c[i] ** 2, Ac[i]] for i in range(s)]
F = [[c[i] ** 2 - 2 * Ac[i]] for i in range(s)]
for name, M in (('E_2', E), ('F_2', F)):
    piv = [i + 1 for i in range(s) if rank(M[:i + 1]) > rank(M[:i])]
    print(fn.split('/')[-1], name, 'pivots', piv)
print('  stages with a_ii = 0 (|a_ii| < 1e-30):', [i + 1 for i in range(s) if abs(A[i][i]) < mp.mpf('1e-30')])
