"""Own structure summary of the author's .sol files (one x per line: lower triangle of A by rows incl. diagonal, then b).
usage: python3 struct_sols.py s file ...   Prints per file: count, and counts of b_1 ~ 0, a_ss ~ 0, c_s ~ 1, b_s, zero rows, c_i ~ 0."""
import sys
import numpy as np
s = int(sys.argv[1]); nA = s * (s + 1) // 2
for fn in sys.argv[2:]:
    X = [np.array(list(map(float, l.split()))) for l in open(fn) if l.strip() and not l.startswith('#')]
    n = len(X); st = dict(b1=0, ass=0, cs1=0, zr=0, c0=0, a11nz=0); bs = []
    for x in X:
        A = np.zeros((s, s)); m = 0
        for i in range(s):
            for j in range(i + 1):
                A[i, j] = x[m]; m += 1
        b = x[nA:nA + s]; c = A.sum(1)
        st['a11nz'] += abs(A[0, 0]) > 1e-6
        st['b1'] += abs(b[0]) < 1e-6; st['ass'] += abs(A[-1, -1]) < 1e-5; st['cs1'] += abs(c[-1] - 1) < 1e-5
        st['zr'] += any(np.abs(A[i]).max() < 1e-6 for i in range(s)); st['c0'] += any(abs(c) < 1e-6)
        bs.append(b[-1])
    print(fn.split('/')[-1], 'n =', n, st, 'b_s range', (min(bs), max(bs)) if bs else None)
