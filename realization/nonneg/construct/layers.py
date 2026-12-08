"""Reduced systems: layer vectors and the zeros they force.

A layer vector L assigns to stage i >= 2 a lower bound L_i for its distance from the output. By lead 2,
a stage of order exactly m has distance >= p-2m-2. Stage i has order at most MAXORD(i-1), the largest order of
a nonnegative method with i-1 stages. Zeros: b_i = 0 unless L_i = 0; a_ij = 0 unless L_j <= L_i + 1.
"""
import itertools
SMIN = {1: 1, 2: 2, 3: 3, 4: 4, 5: 7, 6: 10}  # 6: numerical, used only to shorten searches for p >= 7
def maxord(n, smin=SMIN):
    return max([q for q, v in smin.items() if v <= n], default=0)
def lmin(i, p):
    """least possible layer of stage i (1-based, i >= 2)"""
    return max(0, p - 2 * maxord(i - 1) - 2)
def ok(L, p):
    """L: dict stage -> layer, 1-based. Every layer must be reachable."""
    return all(L[i] >= lmin(i, p) for i in L) and L[max(L)] == 0
def mask(L, s):
    rows = [[] for _ in range(s)]
    for i in range(2, s + 1):
        rows[i-1] = [j - 1 for j in range(1, i) if j == 1 or L[j] <= L[i] + 1]
    return rows, [0] + [i - 1 for i in range(2, s + 1) if L[i] == 0]
