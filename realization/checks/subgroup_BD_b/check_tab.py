"""Proposition 1 and the density claim, with exact random (implicit) tableaux satisfying D(1..n), c = A1."""
import random, sys, time
from fractions import Fraction as F
from bdb import *

rng = random.Random(7)
t0 = time.time()


def random_D_tableau(s, n, T):
    """Random full s x s A and b with sum(b) = T, c := A1 and D(1..n):
    sum_i b_i c_i^(k-1) a_ij = b_j (T^k - c_j^k)/k. Choose c (distinct), b with B(1..n+1), then solve
    the (linear in A) system  A1 = c,  D(k) for k = 1..n."""
    while True:
        c = [F(rng.randint(-9, 9), rng.randint(1, 5)) for _ in range(s)]
        if len(set(c)) == s:
            break
    # b: b^T c^k = T^(k+1)/(k+1), k = 0..n
    rows = [[ci ** k for ci in c] for k in range(n + 1)]
    rhs = [F(T) ** (k + 1) / (k + 1) for k in range(n + 1)]
    b, _ = rref_solve_random(rows, rhs, s, rng)
    # unknowns a_ij, index i*s+j
    rows, rhs = [], []
    for i in range(s):
        r = [F(0)] * (s * s)
        for j in range(s):
            r[i * s + j] = F(1)
        rows.append(r); rhs.append(c[i])
    for k in range(1, n + 1):
        for j in range(s):
            r = [F(0)] * (s * s)
            for i in range(s):
                r[i * s + j] = b[i] * c[i] ** (k - 1)
            rows.append(r); rhs.append(b[j] * (F(T) ** k - c[j] ** k) / k)
    x, _ = rref_solve_random(rows, rhs, s * s, rng)
    A = [[x[i * s + j] for j in range(s)] for i in range(s)]
    assert [sum(r) for r in A] == c
    return A, b


def D_residuals(A, b, n):
    s = len(b)
    T = sum(b)
    c = [sum(r) for r in A]
    out = []
    for k in range(1, n + 1):
        for j in range(s):
            out.append(sum(b[i] * c[i] ** (k - 1) * A[i][j] for i in range(s)) - b[j] * (T ** k - c[j] ** k) / k)
    return out


N = 8
print("[P1a] random exact tableaux with D(1..n), c = A1: alpha satisfies all relations D^k, k <= n, order <=", N)
for n in range(1, 5):
    for T in [F(1), F(-2, 3)]:
        A, b = random_D_tableau(7, n, T)
        assert all(r == 0 for r in D_residuals(A, b, n))
        al, _ = rk_weights(A, b, N)
        d = defects(al, n, N)
        assert all(x == 0 for x in d.values())
        # B(k): (k) alpha(b_(k-1)) = T^k for k <= n+1
        for k in range(1, n + 2):
            bush = canon((LEAF,) * (k - 1))
            assert k * al[bush] == F(T) ** k
        nb = n + 2
        bush = canon((LEAF,) * (nb - 1))
        print(f"    n={n}, T={T}: s=7, {len(d)} relations hold; B(1..{n+1}) hold; "
              f"B({nb}) defect = {nb*al[bush] - F(T)**nb}")

# Prop 1(c) without the span hypothesis: duplicate stages
print("[P1c] duplicated stages: alpha in S_n but D(1..n) fails tableau-wise")
A, b = random_D_tableau(4, 1, F(1))
s = 4
# split stage 0 into two copies with weights b0*w, b0*(1-w) and columns split likewise
w = F(1, 3)
A2 = [[F(0)] * (s + 1) for _ in range(s + 1)]
b2 = [b[0] * w, b[0] * (1 - w)] + b[1:]
def src(i):
    return 0 if i <= 1 else i - 1
for i in range(s + 1):
    for j in range(s + 1):
        a = A[src(i)][src(j)]
        if j == 0:
            a = a * F(2, 5)   # split column 0 unevenly (sum preserved)
        elif j == 1:
            a = a * F(3, 5)
        A2[i][j] = a
al1, _ = rk_weights(A, b, N)
al2, _ = rk_weights(A2, b2, N)
assert al1 == al2
res = D_residuals(A2, b2, 1)
print(f"    same elementary weights as the D(1) tableau (so alpha in S_1); D(1) residuals of the "
      f"5-stage copy: {[str(r) for r in res]}")

# Density: rank of the derivative of (A,b) -> alpha restricted to the tangent space of {D(1..n), c=A1}
print("[dens] rank of d alpha on the tangent space of {(A,b): D(1..n), c = A1}, s = 11, order <= 7")
s, NN = 11, 7


def Dres_dual(Ad, bd, n):
    T = sum(bd, Dual(0))
    c = [sum(r, Dual(0)) for r in Ad]
    out = []
    for k in range(1, n + 1):
        for j in range(s):
            out.append(sum((bd[i] * c[i] ** (k - 1) * Ad[i][j] for i in range(s)), Dual(0))
                       - bd[j] * (T ** k - c[j] ** k) * F(1, k))
    return out


dimS = {}
for n in range(1, 5):
    rowsS, = [None]
    tot = 1
    for M in range(2, NN + 1):
        r_, rels, cols = linear_part(n, M)
        tot += len(cols) - len(rels)
    dimS[n] = tot
    A, b = random_D_tableau(s, n, F(1))
    nv = s * s + s
    def point(d):
        Ad = [[Dual(A[i][j], d[i * s + j]) for j in range(s)] for i in range(s)]
        bd = [Dual(b[i], d[s * s + i]) for i in range(s)]
        return Ad, bd
    # constraint Jacobian (columns = coordinate directions)
    J = []
    for q in range(nv):
        d = [0] * nv; d[q] = 1
        Ad, bd = point(d)
        J.append([x.b for x in Dres_dual(Ad, bd, n)])
    # J is nv x neq (transposed); build neq x nv
    neq = len(J[0])
    Jc = [[J[q][e] for q in range(nv)] for e in range(neq)]
    rc = rank(Jc, nv)
    ker = kernel_basis(Jc, nv)
    trees = all_trees(NN)
    rowsA = []
    for vec in ker:
        Ad, bd = point(vec)
        al, _ = rk_weights(Ad, bd, NN)
        rowsA.append([al[t].b if isinstance(al[t], Dual) else F(0) for t in trees])
    ra = rank(rowsA, len(trees))
    print(f"    n={n}: constraint Jacobian rank {rc} of {neq} equations (full: {rc == neq}); "
          f"tangent dim {len(ker)}; rank of d alpha = {ra}; dim S_n through order 7 = {dimS[n]}")
print(f"elapsed {time.time()-t0:.1f}s")
