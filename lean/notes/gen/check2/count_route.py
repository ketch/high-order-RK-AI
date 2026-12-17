#!/usr/bin/env python3
"""Item 5: the stage count of the route of general_exact_field (Dcount n + n + (1 + Delta(0,e) + e), with Dcount the
recursion of gN_hasDense_Dcount: Dcount n = n for n <= 2, else Dcount q + q + 1 + Delta(q, n-1) + tau(q, n-1),
q = (n+1)//2 - 1) against construction(p) of figures/stage_bounds.py, p = 3..400."""
from functools import lru_cache
from endpoint_spancheck import tri, Delta, construction_count


def tau(q, k):
    return sum(1 for f in range(q + 1, k) if any(tri(m) == f for m in range(f + 1)))


@lru_cache(None)
def Dcount(n):
    if n <= 2:
        return n
    q = (n + 1) // 2 - 1
    return Dcount(q) + q + 1 + Delta(q, n - 1) + tau(q, n - 1)


bad = []
for p in range(3, 401):
    n = (p - 1) // 2
    e = p - n - 2
    route = Dcount(n) + n + (1 + Delta(0, e) + e)
    if route != construction_count(p):
        bad.append((p, route, construction_count(p)))
print("p = 3..400: mismatches:", bad)
print("p = 3..12:", [Dcount((p - 1) // 2) + (p - 1) // 2 + 1 + Delta(0, p - (p - 1) // 2 - 2) + p - (p - 1) // 2 - 2
                    for p in range(3, 13)])
