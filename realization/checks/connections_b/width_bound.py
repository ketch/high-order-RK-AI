"""Checker b: W >= ceil((L(p)-1)/(p-1)) from the lower bounds L(p): orders 5-11 from stage_bounds.md
(6,7,9,11,13,15,17), orders 12-100 from figures/lower_bounds.txt. Lists where W >= 2, 3, 4, 5 first holds and
whether it holds for all larger p up to 100; compares with 0.236 p^{1/2}."""
import math
L = {5: 6, 6: 7, 7: 9, 8: 11, 9: 13, 10: 15, 11: 17}
for line in open('../../../figures/lower_bounds.txt'):
    if line.strip() and not line.startswith('#'):
        p, s = map(int, line.split()); L[p] = s
W = {p: -(-(L[p] - 1) // (p - 1)) for p in L}
for k in (2, 3, 4, 5):
    ps = [p for p in sorted(W) if W[p] >= k]
    if ps:
        first = ps[0]; allafter = all(W[q] >= k for q in W if q >= first)
        print(f"W >= {k}: first p = {first}, holds for all p in [{first},100]: {allafter}; max p with W<{k}: {max([q for q in W if W[q] < k], default=None)}")
for p in (20, 40, 61, 100):
    print(p, "L =", L[p], " (L-1)/(p-1) =", round((L[p]-1)/(p-1), 3), " 0.236 sqrt(p) =", round(0.236*math.sqrt(p), 3))
