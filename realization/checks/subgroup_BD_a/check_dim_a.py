"""Checker a: Proposition 4 (rank of L_M, s_M table), Theorem 6 table 1 + s_p, corollary on order-5 free trees.
L_M: rows (k, v), |v| = M - k, 1 <= k <= min(n, M-1); row = k e_{[v,.^(k-1)]} + e_{v o .^k}.
Rank computed exactly over Q for M <= 8 and modulo p = 2^31 - 1 for M <= 10 (rank mod p = number of rows
certifies full row rank over Q)."""
import sys
from fractions import Fraction as F
from treelib_a import *
from linalg_a import rank_Q, rank_mod_p

NMAX = 10
L = trees_up_to(NMAX)
T = {M: len(L[M]) for M in L}
print("T_M:", [T[M] for M in range(1, NMAX + 1)])
idx = {M: {t: i for i, t in enumerate(L[M])} for M in L}


def LM(M, n):
    rows = []
    for k in range(1, min(n, M - 1) + 1):
        for v in L[M - k]:
            row = [F(0)] * T[M]
            row[idx[M][canon((v,) + (LEAF,) * (k - 1))]] += k
            row[idx[M][with_leaves(v, k)]] += 1
            rows.append(row)
    return rows


notes_table = {
    1: [0, 1, 2, 5, 11, 28, 67, 171, 433],
    2: [0, 0, 1, 3, 7, 19, 47, 123, 318],
    3: [0, 0, 0, 2, 5, 15, 38, 103, 270],
    4: [0, 0, 0, 1, 4, 13, 34, 94, 250],
    5: [0, 0, 0, 1, 3, 12, 32, 90, 241],
    6: [0, 0, 0, 1, 3, 11, 31, 88, 237],
}
S = {}
for n in range(1, 7):
    sM = []
    for M in range(2, NMAX + 1):
        rows = LM(M, n)
        r = len(rows)
        rk = rank_Q(rows, T[M]) if M <= 8 else rank_mod_p(rows, T[M])
        assert rk == r, (n, M, rk, r)
        sM.append(T[M] - r)
    S[n] = sM
    print("n=%d s_2..s_10 =" % n, sM, "matches notes" if sM == notes_table[n] else "DIFFERS from notes")
print("full row rank of L_M for all n<=6, M<=10: ok (exact over Q for M<=8, mod 2^31-1 for M=9,10)")

notes_eff = {3: [1, 1, 1, 1, 1, 1], 4: [2, 1, 1, 1, 1, 1]}  # placeholder, full table below
eff_table = {  # p: T_p+1, n=1..6 (from NOTES Section 7)
    3: [3, 2, 1, 1, 1, 1, 1], 4: [5, 3, 2, 1, 1, 1, 1], 5: [10, 6, 4, 3, 2, 2, 2],
    6: [21, 12, 8, 6, 5, 4, 4], 7: [49, 29, 20, 16, 14, 13, 12], 8: [116, 68, 48, 39, 35, 33, 32],
    9: [287, 172, 124, 104, 95, 91, 89], 10: [720, 434, 319, 271, 251, 242, 238]}
for p in range(3, 11):
    row = [T[p] + 1] + [1 + S[n][p - 2] for n in range(1, 7)]
    print("p=%2d  T_p+1, 1+s_p (n=1..6):" % p, row, "ok" if row == eff_table[p] else "DIFFERS")

# Corollary: s_M = T_M - (T_1+...+T_{M-1}) for M <= n+1; values at M=2..5
for M in range(2, 6):
    print("M=%d: T_M - sum_{j<M} T_j =" % M, T[M] - sum(T[j] for j in range(1, M)))

# order-5 non-pivot trees for n = 3, 4
for n in (3, 4):
    piv = set()
    for k in range(1, min(n, 4) + 1):
        for v in L[5 - k]:
            piv.add(canon((v,) + (LEAF,) * (k - 1)))
    print("n=%d order-5 non-pivot trees:" % n, [tree_str(t) for t in L[5] if t not in piv])
