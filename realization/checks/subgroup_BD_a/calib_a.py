"""Checker a, calibration of treelib_a on known cases."""
import random
from fractions import Fraction as F
from treelib_a import *

N = 7
L = trees_up_to(N)
print("T_M, M=1..%d:" % N, [len(L[M]) for M in range(1, N + 1)])
assert [len(L[M]) for M in range(1, N + 1)] == [1, 1, 2, 4, 9, 20, 48]
TR = all_trees(L, N)

# number of cuts: (chi psi)(t) for chi = psi = e_1 should give e_2 (flow composition)
e1 = exact_flow(L, N)
e2 = exact_flow(L, N, F(2))
assert mult(e1, e1, TR) == e2
print("e_1 e_1 = e_2 through order", N, ": ok")

# classical RK4
A = [[0, 0, 0, 0], [F(1, 2), 0, 0, 0], [0, F(1, 2), 0, 0], [0, 0, 1, 0]]
A = [[F(x) for x in r] for r in A]
b = [F(1, 6), F(1, 3), F(1, 3), F(1, 6)]
a4 = rk_character(A, b, L, N)
assert all(a4[t] == e1[t] for M in range(1, 5) for t in L[M])
assert any(a4[t] != e1[t] for t in L[5])
print("RK4 has order exactly 4: ok")
# RK4 satisfies D(1): check tableau-level and character-level
c = [sum(r) for r in A]
for j in range(4):
    assert sum(b[i] * A[i][j] for i in range(4)) == b[j] * (1 - c[j])
assert all(Dk(a4, 1, v) == 0 for (k, v) in relations(L, N, 1))
print("RK4: tableau D(1) holds and D^1_alpha(v) = 0 for all |v| <= %d: ok" % (N - 1))
# RK4 does not satisfy D(2) (check character level relation fails somewhere)
print("RK4: D^2 relations failing (|v|+2 <= 7):",
      sum(1 for (k, v) in relations(L, N, 2) if k == 2 and Dk(a4, 2, v) != 0))

# product of two random tableaux' characters = character of composed tableau (both orders checked)
rng = random.Random(1)
def rnd_tab(s, explicit=False):
    A = [[F(rng.randint(-4, 4), rng.randint(1, 5)) if (not explicit or j < i) else F(0)
          for j in range(s)] for i in range(s)]
    b = [F(rng.randint(-4, 4), rng.randint(1, 5)) for _ in range(s)]
    return A, b
for trial in range(3):
    A1, b1 = rnd_tab(3)
    A2, b2 = rnd_tab(2)
    al1 = rk_character(A1, b1, L, N)
    al2 = rk_character(A2, b2, L, N)
    Ac, bc = compose_tableaux(A1, b1, A2, b2)
    ac = rk_character(Ac, bc, L, N)
    assert ac == mult(al1, al2, TR)
    assert ac != mult(al2, al1, TR)
print("character(method1 then method2) = alpha1 alpha2 (and != alpha2 alpha1): ok, 3 random pairs")

# associativity and inverse on random characters
x = random_char(L, N, rng); y = random_char(L, N, rng); z = random_char(L, N, rng)
assert mult(mult(x, y, TR), z, TR) == mult(x, mult(y, z, TR), TR)
xi = inverse(x, L, N)
one = identity(L, N)
assert mult(x, xi, TR) == one and mult(xi, x, TR) == one
print("associativity and two-sided inverse on random characters: ok")

# inverse tableau (A - 1 b^T, -b) has the inverse character
A1, b1 = rnd_tab(3)
s = 3
Ai = [[A1[i][j] - b1[j] for j in range(s)] for i in range(s)]
bi = [-x_ for x_ in b1]
assert rk_character(Ai, bi, L, N) == inverse(rk_character(A1, b1, L, N), L, N)
print("character of (A - 1 b^T, -b) = inverse character: ok")

# e_T in S_inf (all k), T = 3/7
eT = exact_flow(L, N, F(3, 7))
assert all(Dk(eT, k, v) == 0 for (k, v) in relations(L, N, N))
print("e_T satisfies all D^k(v), |v|+k <= %d: ok" % N)
print("ALL CALIBRATIONS PASSED")
