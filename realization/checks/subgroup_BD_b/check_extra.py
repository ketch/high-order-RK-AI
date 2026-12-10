"""Extra checks after reading the author's proofs: tableau-level closure (Section 2 of the notes)
and the s_M table for M = 9, 10."""
import random, time, sys
from fractions import Fraction as F
from bdb import *

rng = random.Random(11)

# copied from check_tab.py (own code)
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



rng = random.Random(11)
t0 = time.time()
print("[X1] tableau composition and inverse of D(1..n) tableaux (tableau-level D(1..n) residuals)")
for n in range(1, 4):
    A1, b1 = random_D_tableau(4, n, F(1))
    A2, b2 = random_D_tableau(5, n, F(-1, 3))
    A, b = compose_tableaux(A1, b1, A2, b2)
    rc = D_residuals(A, b, n)
    s = len(b1)
    Ai = [[A1[i][j] - b1[j] for j in range(s)] for i in range(s)]
    bi = [-x for x in b1]
    ri = D_residuals(Ai, bi, n)
    rn = D_residuals(A, b, n + 1)
    print(f"    n={n}: composite residuals all 0: {all(x == 0 for x in rc)}; inverse residuals all 0: "
          f"{all(x == 0 for x in ri)}; composite D(n+1) all 0: {all(x == 0 for x in rn)}")

print("[X2] s_M for M = 9, 10 (rank of L_M, exact)")
for M in [9, 10]:
    T = len(trees_of_order(M))
    row = []
    for n in range(1, 7):
        rows, rels, cols = linear_part(n, M)
        r = rank(rows, len(cols))
        assert r == len(rels)
        row.append(T - r)
    print(f"    M={M}: T_M={T}; s_M for n=1..6: {row}  ({time.time()-t0:.0f}s)")
