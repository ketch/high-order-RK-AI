"""Summarize the structure of the solutions in .sol files from search.py.

usage: python3 classify.py s file1.sol [file2.sol ...]
For each solution: a_11, zero rows (max |a_ij| < 1e-6), stages with |b_i| < 1e-6, c_s, a_ss, stages with |c_i| < 1e-6,
stages with |c_i - 1| < 1e-6 and a_ii ~ 0, and the weighted nodes (|b_i| >= 1e-6).  Counts of each pattern.
Tolerances (1e-6; 1e-4 for the explicit c = 1 test) are loose because solutions next to singular points are accurate only to about 1e-6 in double precision.
"""
import sys
from collections import Counter
import numpy as np

s = int(sys.argv[1])
nA = s * (s + 1) // 2
pat = Counter(); n = 0
for fn in sys.argv[2:]:
    for l in open(fn):
        if l.startswith('#'):
            continue
        x = np.array(list(map(float, l.split())))
        A = np.zeros((s, s)); m = 0
        for i in range(s):
            for j in range(i + 1):
                A[i, j] = x[m]; m += 1
        b = x[nA:nA + s]; c = A.sum(1); tol = 1e-6
        zr = tuple(i + 1 for i in range(s) if np.abs(A[i]).max() < tol)
        zb = tuple(i + 1 for i in range(s) if abs(b[i]) < tol)
        c0 = tuple(i + 1 for i in range(s) if abs(c[i]) < tol)
        exp1 = tuple(i + 1 for i in range(s) if abs(c[i] - 1) < 1e-4 and abs(A[i, i]) < 1e-4)
        a11nz = abs(A[0, 0]) > tol
        wn = np.sort(c[np.abs(b) >= tol])
        key = ('a11!=0' if a11nz else 'a11=0', 'zero rows %s' % (zr,), 'b=0 at %s' % (zb,), 'c=0 at %s' % (c0,),
               'explicit c=1 stages %s' % (exp1,), 'last stage explicit c=1: %s' % (s in exp1,),
               'weighted nodes %s' % np.array2string(wn, precision=4))
        pat[key] += 1; n += 1
print(n, 'solutions')
for k, v in pat.most_common():
    print(v, ' | '.join(k))
