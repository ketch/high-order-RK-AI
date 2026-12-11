"""Diagnose float64 solutions of psearch.jl (x = strict lower A row by row, then b).
Usage: python3 gaps.py WIDTHS FILE [FILE ...]   (WIDTHS: comma-separated w_1..w_{p-1})
For each file prints: max|a_ij|, max|b_i|, the smallest node gap |c_i - c_j| between two stages of the same step,
and the smallest row distance ||A_i - A_j||_inf between two stages of the same step (coalescing stages have both
small, with large opposite weights)."""
import sys, numpy as np
w = [int(v) for v in sys.argv[1].split(',')]
s = 1 + sum(w); m = s * (s - 1) // 2
step = [0] + [k for k, n in enumerate(w, 1) for _ in range(n)]
for f in sys.argv[2:]:
    x = np.array([float(l) for l in open(f) if l.strip()])
    assert len(x) == m + s
    A = np.zeros((s, s)); q = 0
    for i in range(s):
        for j in range(i):
            A[i, j] = x[q]; q += 1
    b = x[m:]; c = A.sum(1)
    gap, rowd, wpair = np.inf, np.inf, None
    for i in range(s):
        for j in range(i):
            if step[i] == step[j]:
                g = abs(c[i] - c[j]); d = np.max(np.abs(A[i] - A[j]))
                if d < rowd: rowd, wpair = d, (j + 1, i + 1, b[j], b[i])
                gap = min(gap, g)
    print(f"{f.split('/')[-1]}: max|a| {np.max(np.abs(A)):.3g} max|b| {np.max(np.abs(b)):.3g} "
          f"min same-step node gap {gap:.2e} min same-step row dist {rowd:.2e} pair {wpair[:2]} b {wpair[2]:.3g},{wpair[3]:.3g}"
          f" | c = {np.array2string(np.round(c, 3), max_line_width=400)}")
