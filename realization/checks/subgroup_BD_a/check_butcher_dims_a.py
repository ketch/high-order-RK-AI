"""Checker a: free parameters per order of the book's D(xi) (generic solve), and comparison with S_xi."""
import random
from fractions import Fraction as F
import check_butcher_a as cb
from treelib_a import *
from linalg_a import solve_affine, rank_Q

L, N, idx = cb.L, cb.N, cb.idx
for xi in (1, 2, 3):
    dims = []
    a, _ = cb.random_D_book(xi, N)
    for M in range(2, N + 1):
        rows = []
        for mt in range(1, min(xi, M - 1) + 1):
            for t in L[mt]:
                for u in L[M - mt]:
                    row = [F(0)] * len(L[M])
                    row[idx[M][graft(t, u)]] += 1
                    row[idx[M][graft(u, t)]] += 1
                    rows.append(row)
        dims.append(len(L[M]) - rank_Q(rows, len(L[M])))
    inS = {n: all(Dk(a, k, v) == 0 for (k, v) in relations(L, N, n)) for n in (1, 2, 3)}
    print("book D(%d): free values at orders 2..%d: %s; random element in S_1, S_2, S_3: %s" % (xi, N, dims, inS))
