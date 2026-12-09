"""Item 2: Jackson-Norsett 1995, Fig. 3 (p. 58), read from the page image. Order and levels."""
from fractions import Fraction as F
from rktrees import order_report, levels

A = [[F(0)] * 6 for _ in range(6)]
A[1][0] = F(1, 3)
A[2][0], A[2][1] = F(4, 25), F(6, 25)
A[3][0], A[3][1], A[3][2] = F(1, 4), F(-3), F(15, 4)
A[4][:4] = [F(6, 81), F(90, 81), F(-50, 81), F(8, 81)]
A[5][:5] = [F(6, 75), F(36, 75), F(10, 75), F(8, 75), F(0)]
b = [F(23, 192), F(0), F(125, 192), F(0), F(-81, 192), F(125, 192)]
print("c =", [str(sum(r)) for r in A])
rep, p = order_report(A, b, 6)
print("(order n, #trees, #satisfied):", rep, " classical order:", p)
lev = levels(A)
print("levels:", lev, " depth:", max(lev) + 1)
