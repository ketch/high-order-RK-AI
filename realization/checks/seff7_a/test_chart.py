"""Checker A, part (a) and library tests.  Exact rational arithmetic throughout.

1. tree counts; 2. product formula vs composition of RK tableaux; 3. d on trees of order p cancels in E;
4. Newton chart <-> (A, b) chart for distinct nodes, both directions, all 85 trees of order <= 7, several random
points; structural claims (Ahat strictly lower triangular with first column e_2, bhat_1 = 1; conversely A strictly
lower triangular, A 1 = c, sum b = 1).
"""
import random, sys, os
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from chk_lib import *

rng = random.Random(20261211)
def rnd(): return Fr(rng.randint(-40, 40), rng.randint(1, 25))
O, Z = Fr(1), Fr(0)

# 1
cnt = [len(trees_of_order(n)) for n in range(1, 8)]
assert cnt == [1, 1, 2, 4, 9, 20, 48], cnt
T7 = all_trees(7)
print("1. tree counts", cnt, "total", len(T7))

# 2: (a1.a2)(t) = weights of "method 1, then method 2"
def rand_tab(s):
    A = [[rnd() if j < i else Z for j in range(s)] for i in range(s)]
    b = [rnd() for _ in range(s)]
    return A, b
T6 = all_trees(6)
for trial in range(3):
    (A1, b1), (A2, b2) = rand_tab(2 + trial), rand_tab(3)
    s1, s2 = len(b1), len(b2)
    A = [[Z] * (s1 + s2) for _ in range(s1 + s2)]
    for i in range(s1):
        for j in range(s1): A[i][j] = A1[i][j]
    for i in range(s2):
        for j in range(s1): A[s1 + i][j] = b1[j]
        for j in range(s2): A[s1 + i][s1 + j] = A2[i][j]
    al1 = rk_weights(A1, b1, T6, O, Z); al2 = rk_weights(A2, b2, T6, O, Z)
    alc = rk_weights(A, b1 + b2, T6, O, Z)
    a1 = lambda t: O if t is None else al1[t]
    bad = [t for t in T6 if prod_char(lambda u: al1[u], lambda u: al2[u], t, O) != alc[t]]
    assert not bad, bad[:3]
print("2. product formula = composition of tableaux, exact, all trees of order <= 6, 3 pairs: OK")

# 3: d on trees of order p does not enter E at order p (and order < p)
s = 7
A, b = rand_tab(s); sb = sum(b); b = [x / sb for x in b]
al = rk_weights(A, b, T7, O, Z)
dtr = [t for t in T7 if 2 <= order(t) <= 7]
dv = [rnd() for _ in dtr]
E1 = eff_residual(al, dv, T7, dtr, O, Z)
dv2 = [v if order(t) < 7 else rnd() for v, t in zip(dv, dtr)]
E2 = eff_residual(al, dv2, T7, dtr, O, Z)
assert E1 == E2
print("3. E(t), |t| <= 7, independent of d on order-7 trees: OK")

# 4: Newton chart
def matmul(X, Y):
    return [[sum((X[i][k] * Y[k][j] for k in range(len(Y))), Z) for j in range(len(Y[0]))] for i in range(len(X))]
def inv(M):
    n = len(M); Au = [list(r) + [O if i == j else Z for j in range(n)] for i, r in enumerate(M)]
    for col in range(n):
        piv = next(r for r in range(col, n) if Au[r][col] != 0)
        Au[col], Au[piv] = Au[piv], Au[col]
        pv = Au[col][col]; Au[col] = [x / pv for x in Au[col]]
        for r in range(n):
            if r != col and Au[r][col] != 0:
                f = Au[r][col]; Au[r] = [x - f * y for x, y in zip(Au[r], Au[col])]
    return [r[n:] for r in Au]
def Gmat(c):
    s = len(c)
    G = [[Z] * s for _ in range(s)]
    for i in range(s):
        for k in range(s):
            v = O
            for l in range(k): v *= (c[i] - c[l])
            G[i][k] = v
    return G

npts = 0
for trial in range(4):
    # Newton -> (A, b)
    c = [Z] + [rnd() for _ in range(s - 1)]
    assert len(set(c)) == s
    Ah = [[Z] * s for _ in range(s)]; Ah[1][0] = O
    for i in range(2, s):
        for j in range(1, i): Ah[i][j] = rnd()
    bh = [O] + [rnd() for _ in range(s - 1)]
    G = Gmat(c); Gi = inv(G)
    A = matmul(matmul(G, Ah), Gi)
    bb = matmul([bh], Gi)[0]
    assert all(A[i][j] == 0 for i in range(s) for j in range(i, s)), "A not strictly lower triangular"
    assert all(sum(A[i]) == c[i] for i in range(s)), "A 1 != c"
    assert sum(bb) == 1
    alA = rk_weights(A, bb, T7, O, Z)
    alN = newton_weights(c, Ah, bh, T7, O, Z)
    assert all(alA[t] == alN[t] for t in T7)
    # (A, b) -> Newton
    A = [[rnd() if j < i else Z for j in range(s)] for i in range(s)]
    c = [sum(r) for r in A]
    assert len(set(c)) == s
    bb = [rnd() for _ in range(s)]; bb[0] = 1 - sum(bb[1:])
    G = Gmat(c); Gi = inv(G)
    Ah = matmul(matmul(Gi, A), G)
    bh = matmul([bb], G)[0]
    assert all(Ah[i][j] == 0 for i in range(s) for j in range(i, s)), "Ahat not strictly lower triangular"
    assert Ah[1][0] == 1 and all(Ah[i][0] == 0 for i in range(2, s)), "first column of Ahat is not e_2"
    assert bh[0] == 1
    alA = rk_weights(A, bb, T7, O, Z)
    alN = newton_weights(c, Ah, bh, T7, O, Z)
    assert all(alA[t] == alN[t] for t in T7)
    npts += 2
print(f"4. Newton chart = (A, b) chart for distinct nodes: {npts} random rational points (s = 7), weights of all "
      f"{len(T7)} trees equal exactly (difference 0); structural claims hold: OK")
