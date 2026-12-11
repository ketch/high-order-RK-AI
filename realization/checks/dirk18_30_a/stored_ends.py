"""stored_ends.py: positive control for the conclusion of Section A on the stored minimal (or record) DIRK methods:
is the first row of A literally zero (c_1 = a_11 = 0), and is the last stage of the form a_ss = 0, c_s = 1 (then
A e_s = 0, C e_s = e_s, an origin column)?  Also: number of stages with c_i = 0 and a_ii = 0 (candidates for the
last stage of an origin row).  Run from the repository root: python3 realization/checks/dirk18_30_a/stored_ends.py FILES"""
import sys
from mpmath import mp, mpf
mp.dps = 60
for fn in sys.argv[1:]:
    A = {}; s = 0
    for line in open(fn):
        w = line.split()
        if w and w[0] == 'a': i, j = int(w[1]), int(w[2]); A[(i, j)] = mpf(w[3]); s = max(s, i)
    c = [sum(A.get((i, j), 0) for j in range(1, i+1)) for i in range(1, s+1)]
    row1 = max(abs(A.get((1, j), 0)) for j in range(1, s+1))
    zero_stages = [i for i in range(1, s+1) if abs(c[i-1]) < mpf(10)**-40 and abs(A.get((i, i), 0)) < mpf(10)**-40]
    print('%s: %d stages; max|row 1 of A| = %s; a_ss = %s; c_s - 1 = %s; stages with c_i = a_ii = 0: %s' %
          (fn.split('/')[-1], s, mp.nstr(row1, 3), mp.nstr(A.get((s, s), 0), 3), mp.nstr(c[-1]-1, 3), zero_stages))
