"""Exact rational witness for G(r;6,6) with r = t^3 - 15/8 t^2 + 15/14 t - 5/28 (moments
(-1/1120, 0, 0, 0, 1/28224)), from a ChatGPT review (2026-12-04), verified by the manager: checks
b^T w c = int_0^1 r (w.t) for all 31 spine words of length <= 4 (A -> integrate from 0, C -> times t)."""
from fractions import Fraction as F
import itertools
A = [[F(0)] * 6 for _ in range(6)]
A[1][0] = F(1)
A[2][:2] = [F(5, 8), F(-1, 8)]
A[3][:3] = [F(38, 81), F(-7, 81), F(-4, 81)]
A[4][:4] = [F(5 * v, 194481) for v in (14285, -2428, -1408, -1188)]
A[5][:5] = [F(63 * v, 110) for v in (6776, -1375, -2080, 5940, -9261)]
b = [F(0), F(1, 7168), F(-1, 154), F(27, 896), F(-9261, 281600), F(1, 3386880)]
c = [sum(row) for row in A]
r = {0: F(-5, 28), 1: F(15, 14), 2: F(-15, 8), 3: F(1)}
integ = lambda poly: sum(rc * pc / F(i + j + 1) for i, rc in r.items() for j, pc in poly.items())
n = 0
for L in range(5):
    for w in itertools.product("AC", repeat=L):
        v, poly = c[:], {1: F(1)}
        for op in reversed(w):
            if op == "A":
                v = [sum(A[i][j] * v[j] for j in range(6)) for i in range(6)]
                poly = {d + 1: co / F(d + 1) for d, co in poly.items()}
            else:
                v = [c[i] * v[i] for i in range(6)]
                poly = {d + 1: co for d, co in poly.items()}
        assert sum(b[i] * v[i] for i in range(6)) == integ(poly), "".join(w)
        n += 1
print(f"all {n} weighted spine conditions hold exactly; c = {[str(x) for x in c]}")
