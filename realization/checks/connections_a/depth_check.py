"""Independent check of the depths in realization/connections/NOTES.md, Section 3.2.

Reads 'a i j value' lines as Decimal (no float conversion), builds the dependency DAG of
entries with |a_ij| > tol for several tolerances, and reports stages, depth (number of stages
on the longest chain), width and stages per level.  Also reports the smallest nonzero |a_ij|
and the number of entries in each magnitude band, so one can see whether the depth depends
on the tolerance.  Also checks that the method is explicit (no a_ij with j >= i).
Usage: python3 depth_check.py FILE [FILE ...]
"""
import sys
from decimal import Decimal, getcontext
from collections import Counter

getcontext().prec = 200
TOLS = [Decimal(0), Decimal('1e-60'), Decimal('1e-30'), Decimal('1e-12')]


def read(path):
    a, b, n = {}, {}, 0
    for line in open(path):
        if line.startswith('#'):
            continue
        parts = line.split()
        if len(parts) == 4 and parts[0] == 'a':
            i, j = int(parts[1]), int(parts[2])
            assert j < i, (path, line)
            a[(i, j)] = Decimal(parts[3])
            n = max(n, i)
        elif len(parts) == 3 and parts[0] == 'b':
            b[int(parts[1])] = Decimal(parts[2])
            n = max(n, int(parts[1]))
    return n, a, b


def profile(n, a, tol):
    preds = {i: [] for i in range(1, n + 1)}
    for (i, j), v in a.items():
        if abs(v) > tol:
            preds[i].append(j)
    lev = {}
    for i in range(1, n + 1):
        lev[i] = 1 + max(lev[j] for j in preds[i]) if preds[i] else 0
    cnt = Counter(lev.values())
    depth = max(lev.values()) + 1
    return depth, max(cnt.values()), [cnt[k] for k in range(depth)]


for path in sys.argv[1:]:
    n, a, b = read(path)
    nz = [abs(v) for v in a.values() if v != 0]
    small = sorted(nz)[:3]
    print(f"{path}: stages {n}, entries listed {len(a)}, exactly zero {sum(1 for v in a.values() if v == 0)}, "
          f"smallest nonzero |a_ij| {[f'{float(x):.2e}' for x in small]}, b_i = 0: {sum(1 for v in b.values() if v == 0)}")
    for tol in TOLS:
        d, w, prof = profile(n, a, tol)
        print(f"   tol {float(tol):.0e}: depth {d}, width {w}, per level {prof}")
