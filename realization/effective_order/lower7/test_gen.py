"""Sanity check of gen_ms.build: the equations vanish (mod P) at Butcher's 1969 effective-order-5 method
with the beta computed by ../effcheck.py, and do not all vanish at order 6."""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from fractions import Fraction as F
from effcheck import check_effective
from trees import trees_of_order, order
import gen_ms
A = [[0] * 5 for _ in range(5)]
A[1][0] = F(1, 5); A[2][1] = F(2, 5); A[3][0] = F(3, 16); A[3][2] = F(5, 16)
A[4][0] = F(1, 4); A[4][2] = F(-5, 4); A[4][3] = F(2)
b = [F(1, 6), F(0), F(0), F(2, 3), F(1, 6)]
eff, beta = check_effective(A, b, 6, verbose=False)
print("effective order", eff)
P = 2147483629
def red(x):
    x = F(x)
    return x.numerator * pow(x.denominator, -1, P) % P
for p in (5, 6):
    names, eqs, _ = gen_ms.build(5, p, P=P)
    btrees = [t for n in range(2, p) for t in trees_of_order(n)]
    val = {}
    for i in range(2, 6):
        val[f"c{i}"] = red(sum(A[i - 1]))
    for i in range(3, 6):
        for j in range(2, i):
            val[f"a{i}_{j}"] = red(A[i - 1][j - 1])
    for i in range(1, 6):
        val[f"b{i}"] = red(b[i - 1])
    for k, t in enumerate(btrees):
        val[f"z{k}"] = red(beta.get(t, 0)) if order(t) < 5 else 0
    pt = [val[n] for n in names]
    nz = [k for k, q in enumerate(eqs) if q(*pt) != 0]
    print("p =", p, "equations", len(eqs), "nonzero at Butcher's method:", len(nz))
