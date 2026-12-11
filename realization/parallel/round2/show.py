"""Print a psearch.jl solution (x = strict lower A row by row, then b) as a tableau with steps.
Usage: python3 show.py WIDTHS FILE"""
import sys, numpy as np
np.set_printoptions(linewidth=250, precision=4, suppress=True)
w = [int(v) for v in sys.argv[1].split(',')]
s = 1 + sum(w); m = s * (s - 1) // 2
step = [0] + [k for k, n in enumerate(w, 1) for _ in range(n)]
x = np.array([float(l) for l in open(sys.argv[2]) if l.strip()])
A = np.zeros((s, s)); q = 0
for i in range(s):
    for j in range(i):
        A[i, j] = x[q]; q += 1
b = x[m:]; c = A.sum(1)
print("step", step); print("c", c); print("b", b)
print("A"); print(A)
# simplifying-assumption residuals per stage
print("C(2) row residual A c - c^2/2:", A @ c - c**2 / 2)
print("C(3) row residual A c^2 - c^3/3:", A @ c**2 - c**3 / 3)
print("D(1) col residual b A - b(1-c):", b @ A - b * (1 - c))
print("D(2) col residual b C A - b(1-c^2)/2:", (b * c) @ A - b * (1 - c**2) / 2)
