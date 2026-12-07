"""Stage bounds from NOTES.md, Corollary 3.  Run: python3 bound.py
d[k]: smallest value of dim F_k compatible with  dim F_5 >= 5,  growth >= 2 (growth/PROOF.md),  Theorem 1 (two steps)
and Theorem 2 (one step).  The minimum is found by dynamic programming over the last growth."""
from math import inf, sqrt
def one(j):                       # least g with j+1 <= 6(g+1)^2 + g
    g = 0
    while j + 1 > 6*(g+1)**2 + g: g += 1
    return g
def two(j):                       # least delta with j+1 <= delta^2 + 5 delta + 3
    g = 0
    while j + 1 > g*g + 5*g + 3: g += 1
    return g
def dims(K):
    G = 2*two(K) + 5; best = {0: 5}; d = {5: 5}       # best[g] = least d_k with d_k - d_{k-1} = g (no condition at k = 5)
    for k in range(5, K):
        new = {}
        for g in range(max(2, one(k)), G):
            v = min((b for h, b in best.items() if k == 5 or g + h >= two(k-1)), default=inf)
            if v < inf: new[g] = v + g
        best = new; d[k+1] = min(best.values())
    return d
K = 2500; d = dims(K)
for q in (6, 10, 20, 40, 45, 50, 75, 100, 250, 500, 1000, 2500):
    p = 2*q; n = q + 1 + d[q] + d[q-1]; print(f'p = {p:6d}: at least {n:9d} stages; 5q-11 = {5*q-11:7d}; stages/p = {n/p:7.2f}; stages/p^1.5 = {n/p**1.5:.4f} (limit {1/(3*sqrt(2)):.4f})')
first = next(q for q in range(6, K) if q + 1 + d[q] + d[q-1] > 5*q - 11); print('first even order with an improvement over 5q-11:', 2*first)
print('least j with growth >= g in one step (Theorem 2):', {g: next(j for j in range(K) if one(j) >= g) for g in range(1, 8)})
print('least j with growth >= g in two steps (Theorem 1):', {g: next(j for j in range(K) if two(j) >= g) for g in range(1, 10)})
