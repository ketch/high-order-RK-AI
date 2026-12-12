"""List the control solutions whose last stage is not explicit at node 1, with their end structure.
usage: python3 odd_ctrl.py s file ...  For each such x: diag(A), c, b, and the smallest singular values of [A; C - I]
(an origin column x has Ax = 0, Cx = x), plus the residual-free structure (stages with c_i ~ 1 and a_ii ~ 0)."""
import sys
import numpy as np
s = int(sys.argv[1]); nA = s * (s + 1) // 2
np.set_printoptions(precision=5, suppress=False, linewidth=200)
for fn in sys.argv[2:]:
    for k, l in enumerate(open(fn)):
        if not l.strip() or l.startswith('#'):
            continue
        x = np.array(list(map(float, l.split())))
        A = np.zeros((s, s)); m = 0
        for i in range(s):
            for j in range(i + 1):
                A[i, j] = x[m]; m += 1
        b = x[nA:nA + s]; c = A.sum(1)
        if abs(A[-1, -1]) < 1e-5 and abs(c[-1] - 1) < 1e-5:
            continue
        sv = np.linalg.svd(np.vstack([A, np.diag(c - 1)]), compute_uv=False)
        _, _, Vt = np.linalg.svd(np.vstack([A, np.diag(c - 1)]))
        print(fn.split('/')[-1], 'line', k, 'max|x| %.3g' % np.abs(x).max())
        print('  diag', np.diag(A)); print('  c   ', c); print('  b   ', b)
        print('  sv of [A; C-I]', sv[-3:], ' null vector', Vt[-1])
