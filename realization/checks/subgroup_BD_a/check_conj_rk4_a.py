"""Checker a: an all-RK counterexample to normality: RK4 (in S_1 = Butcher's D(1)) conjugated by explicit Euler.
Tableau of 'Euler, then RK4, then Euler^-1' (Euler^-1 = (A - 1 b^T, -b) = ([[-1]], [-1]))."""
from fractions import Fraction as F
from treelib_a import *
N = 6
L = trees_up_to(N); TR = all_trees(L, N)
A4 = [[F(x) for x in r] for r in [[0, 0, 0, 0], [F(1, 2), 0, 0, 0], [0, F(1, 2), 0, 0], [0, 0, 1, 0]]]
b4 = [F(1, 6), F(1, 3), F(1, 3), F(1, 6)]
Ae, be = [[F(0)]], [F(1)]
Aei, bei = [[F(-1)]], [F(-1)]
A, b = compose_tableaux(Ae, be, A4, b4)
A, b = compose_tableaux(A, b, Aei, bei)
s = len(b)
a = rk_character(A, b, L, N)
ge = mult(mult(rk_character(Ae, be, L, N), rk_character(A4, b4, L, N), TR), inverse(rk_character(Ae, be, L, N), L, N), TR)
assert a == ge
a4 = rk_character(A4, b4, L, N)
print("RK4 in S_1 through order %d:" % N, all(Dk(a4, 1, v) == 0 for (k, v) in relations(L, N, 1)))
bad = [(tree_str(v), str(Dk(a, 1, v))) for (k, v) in relations(L, N, 1) if Dk(a, 1, v) != 0]
print("6-stage conjugate tableau: sum b =", sum(b), "; D^1 relations violated (|v| <= %d): %d; first: %s" % (N - 1, len(bad), bad[:3]))
c = [sum(r) for r in A]
print("tableau D(1) residuals b^T A - b^T(1 - C):", [str(sum(b[i] * A[i][j] for i in range(s)) - b[j] * (1 - c[j])) for j in range(s)])
