"""Calibration of bdb.py on known cases (exact rationals)."""
import random
from fractions import Fraction as F
from bdb import *

rng = random.Random(1)
N = 8
print("tree counts", [len(trees_of_order(m)) for m in range(1, N + 1)])
assert [len(trees_of_order(m)) for m in range(1, 9)] == [1, 1, 2, 4, 9, 20, 48, 115]

L = LEAF
t = {1: L, 2: (L,), 3: (L, L), 4: ((L,),), 5: (L, L, L), 6: canon((L, (L,))),
     7: ((L, L),), 8: (((L,),),)}
a = random_char(N, rng)
b = random_char(N, rng)
ab = product(a, b, N)
A = {i: a[t[i]] for i in t}
B = {i: b[t[i]] for i in t}
# Book Table 383(I) via (383d): (ab)(t_i) = a_i + b(Lambda(a, t_i))
book = {
    3: A[3] + A[1] ** 2 * B[1] + 2 * A[1] * B[2] + B[3],
    4: A[4] + A[2] * B[1] + A[1] * B[2] + B[4],
    6: A[6] + A[1] * A[2] * B[1] + (A[1] ** 2 + A[2]) * B[2] + A[1] * B[3] + A[1] * B[4] + B[6],
    7: A[7] + A[3] * B[1] + A[1] ** 2 * B[2] + 2 * A[1] * B[4] + B[7],
    8: A[8] + A[4] * B[1] + A[2] * B[2] + A[1] * B[4] + B[8],
}
for i, val in book.items():
    assert ab[t[i]] == val, i
print("product agrees with Butcher (2016) Table 383(I) for t3, t4, t6, t7, t8")

ai = inverse(a, N)
bookinv = {
    5: 3 * A[1] * A[3] - 3 * A[2] * A[1] ** 2 + A[1] ** 4 - A[5],
    6: A[1] * A[3] + A[1] * A[4] + A[2] ** 2 - 3 * A[2] * A[1] ** 2 + A[1] ** 4 - A[6],
    7: 2 * A[1] * A[4] + A[1] * A[3] - 3 * A[1] ** 2 * A[2] + A[1] ** 4 - A[7],
    8: 2 * A[1] * A[4] + A[2] ** 2 - 3 * A[1] ** 2 * A[2] + A[1] ** 4 - A[8],
}
for i, val in bookinv.items():
    assert ai[t[i]] == val, i
assert all(v == 0 for v in product(ai, a, N).values())
assert all(v == 0 for v in product(a, ai, N).values())
print("inverse agrees with Table 383(II) for t5..t8; left and right inverse checked to order", N)

# associativity
c = random_char(N, rng)
assert product(product(a, b, N), c, N) == product(a, product(b, c, N), N)
print("associativity checked to order", N)

# tableau composition: method 1 then method 2  <->  alpha1 alpha2
def rand_tab(s):
    A = [[F(rng.randint(-3, 3), rng.randint(1, 3)) if j < i else F(0) for j in range(s)] for i in range(s)]
    b = [F(rng.randint(-3, 3), rng.randint(1, 3)) for _ in range(s)]
    return A, b
A1, b1 = rand_tab(3); A2, b2 = rand_tab(4)
w1, _ = rk_weights(A1, b1, N); w2, _ = rk_weights(A2, b2, N)
Ac, bc = compose_tableaux(A1, b1, A2, b2)
wc, _ = rk_weights(Ac, bc, N)
assert wc == product(w1, w2, N)
assert wc != product(w2, w1, N)
print("weights of (method 1 then method 2) = alpha1 alpha2 (not alpha2 alpha1), order", N)

# RK4: order 4 and D(1)
h = F(1, 2)
A4 = [[0, 0, 0, 0], [h, 0, 0, 0], [0, h, 0, 0], [0, 0, 1, 0]]
A4 = [[F(x) for x in r] for r in A4]
b4 = [F(1, 6), F(1, 3), F(1, 3), F(1, 6)]
w4, _ = rk_weights(A4, b4, N)
e1 = exact(1, N)
assert all(w4[t_] == e1[t_] for t_ in all_trees(4))
assert any(w4[t_] != e1[t_] for t_ in trees_of_order(5))
d1 = defects(w4, 1, N)
assert all(v == 0 for v in d1.values()), "RK4 should satisfy D(1)"
d2 = defects(w4, 2, N)
print("RK4: order 4 exactly; D^1 defects all 0 to order", N,
      "; number of nonzero D^2 defects:", sum(1 for k, v in d2.items() if v != 0 and k[0] == 2))

# exact flow in S_inf (n = N-1 covers all relations of order <= N)
for T in [F(1), F(2, 3), F(-5, 2)]:
    assert all(v == 0 for v in defects(exact(T, N), N - 1, N).values())
print("e_T satisfies all relations of order <=", N, "for T = 1, 2/3, -5/2")
print("CALIBRATION OK")
