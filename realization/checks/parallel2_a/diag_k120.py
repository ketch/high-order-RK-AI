"""k120: the close level-1 pair (stages 2, 3). Prints the float64 start point (rkjit layout) and the polished file's
values of c_2, c_3, b_2, b_3, and the columns a_i2, a_i3 (i >= 5), with the divided-difference split
b_2 K_2 + b_3 K_3 = (b_2 + b_3) K_mid + (b_2 - b_3)(c_2 - c_3)/2 * (K_2 - K_3)/(c_2 - c_3)."""
import sys
from mpmath import mp, mpf, nstr
mp.dps = 80
start, pol = sys.argv[1], sys.argv[2]
x = [float(l) for l in open(start) if l.strip()]
s = 25; m = s * (s - 1) // 2
row = lambda i: x[(i - 1) * (i - 2) // 2:(i - 1) * i // 2]
c2, c3 = sum(row(2)), sum(row(3)); b2, b3 = x[m + 1], x[m + 2]
print(f"float64 start: c2 {c2:.6f} c3 {c3:.6f} gap {abs(c2-c3):.3e}  b2 {b2:.5f} b3 {b3:.5f}")
A = {}; b = {}
for l in open(pol):
    w = l.split()
    if not w or w[0].startswith('#'): continue
    if w[0] == 'a': A[(int(w[1]), int(w[2]))] = mpf(w[3])
    else: b[int(w[1])] = mpf(w[2])
c = {i: sum(v for (ii, j), v in A.items() if ii == i) for i in range(1, s + 1)}
print(f"polished: c2 {nstr(c[2], 8)} c3 {nstr(c[3], 8)} gap {nstr(abs(c[2]-c[3]), 6)}  b2 {nstr(b[2], 6)} b3 {nstr(b[3], 6)}  "
      f"b2+b3 {nstr(b[2]+b[3], 4)}  (b2-b3)(c2-c3)/2 {nstr((b[2]-b[3])*(c[2]-c[3])/2, 4)}")
print("i: a_i2, a_i3, a_i2+a_i3, (a_i2-a_i3)(c2-c3)/2")
for i in range(5, s + 1):
    u, v = A.get((i, 2), mpf(0)), A.get((i, 3), mpf(0))
    print(f"{i:2d}: {nstr(u, 5):>10} {nstr(v, 5):>10} {nstr(u+v, 5):>10} {nstr((u-v)*(c[2]-c[3])/2, 3):>10}")
