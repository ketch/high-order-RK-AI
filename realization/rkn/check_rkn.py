"""Validation of rkn_trees.py on known methods (exact rational arithmetic)."""
from fractions import Fraction as F
from rkn_trees import *

# number of SN-trees per order, and HNW Table 14.3 gamma values for orders <= 5
print('SN-trees per order (all, linear):', [(n, len(trees_of_order(n)), sum(is_linear(t) for t in trees_of_order(n))) for n in range(1, 11)])
g = sorted(int(gamma(t)) for n in range(1, 6) for t in trees_of_order(n))
print('gammas orders<=5:', g, ' HNW Table 14.3:', sorted([1, 2, 3, 6, 4, 8, 24, 5, 10, 20, 30, 60, 120]))

# HNW Table 14.2: Nystrom order 4 (3 stages) and order 5 (4 stages)
A4 = [[0, 0, 0], [F(1, 8), 0, 0], [0, F(1, 2), 0]]
c4 = [F(0), F(1, 2), F(1)]
b4 = [F(1, 6), F(1, 3), F(0)]
d4 = [F(1, 6), F(4, 6), F(1, 6)]
print('Nystrom order-4 method: order', order_of(A4, c4, d4, b4))

A5 = [[0, 0, 0, 0], [F(1, 50), 0, 0, 0], [F(-1, 27), F(7, 27), 0, 0], [F(3, 10), F(-2, 35), F(9, 35), 0]]
c5 = [F(0), F(1, 5), F(2, 3), F(1)]
b5 = [F(14, 336), F(100, 336), F(54, 336), F(0)]
d5 = [F(14, 336), F(125, 336), F(162, 336), F(35, 336)]
print('Nystrom order-5 method: order', order_of(A5, c5, d5, b5))
# perturbation test: change one coefficient, order must drop
A5p = [r[:] for r in A5]; A5p[3][2] += F(1, 1000)
print('perturbed order-5 method: order', order_of(A5p, c5, d5, b5))

# classical RK4 turned into RKN via (14.5): abar = A^2, bbar = b A, d = b (order 4 expected)
Ark = [[0, 0, 0, 0], [F(1, 2), 0, 0, 0], [0, F(1, 2), 0, 0], [0, 0, F(1), 0]]
brk = [F(1, 6), F(1, 3), F(1, 3), F(1, 6)]
A2 = [[sum(Ark[i][k] * Ark[k][j] for k in range(4)) for j in range(4)] for i in range(4)]
bb = [sum(brk[i] * Ark[i][j] for i in range(4)) for j in range(4)]
crk = [sum(r) for r in Ark]
print('RK4 as RKN: order', order_of(A2, crk, brk, bb))
