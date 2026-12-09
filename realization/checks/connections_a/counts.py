"""Checks of the counts in realization/connections/NOTES.md, Sections 1.3 and 5.1.
(1) N_p = number of rooted trees with 1..p vertices (A000081, computed by the standard recurrence),
    least s with s(s+1)/2 >= N_p, and least s with s(s+1)/2 >= 2^(p-1).
(2) Processor bound W >= ceil-type bound: least integer W with 1 + (p-1) W >= L(p), L from
    figures/lower_bounds.txt (p >= 12) and stage_bounds.md (p = 5..11).
"""
from math import isqrt
import os

def a81(nmax):
    a = [0, 1]
    for n in range(1, nmax):
        s = 0
        for k in range(1, n + 1):
            d_sum = sum(d * a[d] for d in range(1, k + 1) if k % d == 0)
            s += d_sum * a[n - k + 1]
        a.append(s // n)
    return a

a = a81(31)
def least_s(N):
    s = isqrt(2 * N)
    while s * (s + 1) // 2 < N: s += 1
    while s > 0 and (s - 1) * s // 2 >= N: s -= 1
    return s
for p in [10, 12, 15, 20, 31]:
    N = sum(a[1:p + 1])
    print(f"p={p}: N_p={N} ({N:.2e}), generic l_p >= {least_s(N)}, generic in G_cat >= {least_s(2**(p-1))}")

L = {5: 6, 6: 7, 7: 9, 8: 11, 9: 13, 10: 15, 11: 17}
here = os.path.dirname(os.path.abspath(__file__))
for line in open(os.path.join(here, '..', '..', '..', 'figures', 'lower_bounds.txt')):
    if line.startswith('#') or not line.strip(): continue
    p, s = map(int, line.split()); L[p] = s
W = {p: -(-(L[p] - 1) // (p - 1)) for p in L}  # ceil((L-1)/(p-1))
for w in range(2, 6):
    ps = [p for p in sorted(W) if W[p] >= w]
    print(f"W >= {w} at p in: {ps[:3]}...{ps[-3:]} (count {len(ps)}); all p in [{min(ps)},100]: {ps == list(range(min(ps), 101))}" if ps else f"W >= {w}: none")
print("bound at p = 17, 18, 60, 61, 100:", {p: (L[p], W[p]) for p in [17, 18, 60, 61, 100]})
