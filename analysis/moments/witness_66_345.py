"""Exact rational witness for G(r;6,6), pattern {3,4,5}: r = t^3 - 2 t^2 + 5/4 t - 5/21 (moments
(-1/420, -1/5040, 0, 0, 0)), from a ChatGPT review (2026-12-04), verified by the manager: checks
b^T w c = int_0^1 r (w.t) for all 31 spine words of length <= 4 (A -> integrate from 0, C -> times t)."""
from fractions import Fraction as F
import itertools
A = [[F(0)] * 6 for _ in range(6)]
for i, ci in ((1, F(1)), (2, F(1, 2)), (3, F(1, 4)), (4, F(1, 5))):
    A[i][0] = ci
A[5][:5] = [F(1, 840), F(1, 120960), F(-1, 3780), F(4, 945), F(-125, 24192)]
b = [F(0), F(1, 60480), F(-1, 945), F(32, 945), F(-625, 12096), F(1)]
c = [sum(row) for row in A]
r = {0: F(-5, 21), 1: F(5, 4), 2: F(-2), 3: F(1)}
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
