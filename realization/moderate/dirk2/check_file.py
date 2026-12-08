"""Checks a tableau file (lines 'a i j value', 'b i value') without using the construction: lower triangular, number of stages, zero
diagonal entries, all rooted trees up to order N, series test for two random nonlinear systems.
usage: python3 check_file.py FILE ORDER TREES DIGITS"""
import sys, numpy as np, mpmath as mp
mp.mp.dps = int(sys.argv[4])
from trees import max_defect
from series import test
rows = [l.split() for l in open(sys.argv[1]) if l.strip() and l[0] != '#']; s = max(int(r[1]) for r in rows); A = np.array([[mp.mpf(0)]*s for _ in range(s)], dtype=object); b = np.array([mp.mpf(0)]*s, dtype=object)
for r in rows:
    if r[0] == 'a': assert int(r[2]) <= int(r[1]); A[int(r[1])-1, int(r[2])-1] = mp.mpf(r[3])
    else: assert r[0] == 'b'; b[int(r[1])-1] = mp.mpf(r[2])
p, N = int(sys.argv[2]), int(sys.argv[3]); print('stages', s, 'explicit stages', [i+1 for i in range(s) if A[i, i] == 0], 'max|A|', mp.nstr(max(abs(v) for v in A.ravel()), 5), 'max|b|', mp.nstr(max(abs(v) for v in b), 5))
print('nodes', [mp.nstr(v, 5) for v in A.sum(1)])
for sd in (1, 2):
    d = test(A, b, p+2, sd); print('series, system', sd, 'orders 1..%d: max defect' % p, '%.1e' % max(d[:p]), '| orders %d, %d:' % (p+1, p+2), ['%.1e' % v for v in d[p:]]); assert max(d[:p]) < 1e-20 and d[p] > 1e-14
t = max_defect(A, b, N); print('all trees up to order', N, 'max defect', '%.1e' % max(t)); assert max(t) < 1e-20
B = A.copy(); B[20, 3] += mp.mpf(10)**-6; B[20, 0] -= mp.mpf(10)**-6; print('control (one entry changed by 1e-6, row sum kept):', ['%.0e' % v for v in test(B, b, p, 1)])
