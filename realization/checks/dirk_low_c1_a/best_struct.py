"""Structure of the best points (.best) of the a_11 != 0 searches: residual header, smallest row norm, b_1, column-1 use,
the closest pair of rows (relative distance) and their weights.
usage: python3 best_struct.py s file ..."""
import sys
import numpy as np
s = int(sys.argv[1]); nA = s * (s + 1) // 2
for fn in sys.argv[2:]:
    L = [l for l in open(fn)]
    hdr = [l.strip() for l in L if l.startswith('#')]
    x = np.array(list(map(float, [l for l in L if l.strip() and not l.startswith('#')][0].split())))
    A = np.zeros((s, s)); m = 0
    for i in range(s):
        for j in range(i + 1):
            A[i, j] = x[m]; m += 1
    b = x[nA:nA + s]; c = A.sum(1)
    rn = np.abs(A).max(1)
    best = (1e9, 0, 0)
    for i in range(s):
        for j in range(i + 1, s):
            d = np.abs(np.r_[A[i] - A[j], c[i] - c[j]]).max()
            if d < best[0]:
                best = (d, i + 1, j + 1)
    print(fn.split('/')[-1], hdr[0][:70] if hdr else '')
    print('   a11 %.3g  min row max-norm %.2e at stage %d  b1 %.2e  max|a_i1| (i>1) %.2e  closest rows %d,%d dist %.1e weights %.3g %.3g  max|x| %.3g'
          % (A[0, 0], rn.min(), rn.argmin() + 1, b[0], np.abs(A[1:, 0]).max(), best[1], best[2], best[0], b[best[1] - 1], b[best[2] - 1], np.abs(x).max()))
