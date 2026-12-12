"""p = 9 controls (.sol, s = 10): stages with |a_ii| < 1e-5, max |Ac - c^2/2|, zero rows."""
import sys
import numpy as np
s = 10; nA = 55
for fn in sys.argv[1:]:
    for l in open(fn):
        if not l.strip() or l.startswith('#'):
            continue
        x = np.array(list(map(float, l.split())))
        A = np.zeros((s, s)); m = 0
        for i in range(s):
            for j in range(i + 1):
                A[i, j] = x[m]; m += 1
        c = A.sum(1)
        print(fn.split('/')[-1], 'zero diag at', [i + 1 for i in range(s) if abs(A[i, i]) < 1e-5],
              'max|Ac-c^2/2| %.1e' % np.abs(A @ c - c * c / 2).max(), 'c_s %.7f' % c[-1])
