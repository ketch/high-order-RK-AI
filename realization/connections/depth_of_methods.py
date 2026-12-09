"""Depth (number of sequential stages) and width of stored explicit RK methods.

Depth = number of vertices on the longest chain i1 < i2 < ... with a_{i(k+1), i(k)} != 0,
i.e. the number of "effective stages" on unlimited processors (van der Houwen-Sommeijer 1990).
Width = largest number of stages on one level (level = longest chain ending at the stage).
Entries with |a_ij| < TOL are treated as zero.  Reads files with lines 'a i j value'.
Usage: python3 depth_of_methods.py FILE [FILE ...]
"""
import sys
from collections import Counter

TOL = 1e-30


def read(path):
    a = {}
    n = 0
    for line in open(path):
        parts = line.split()
        if len(parts) == 4 and parts[0] == 'a':
            i, j, v = int(parts[1]), int(parts[2]), float(parts[3])
            n = max(n, i)
            if abs(v) > TOL:
                a[(i, j)] = v
        elif len(parts) == 3 and parts[0] == 'b':
            n = max(n, int(parts[1]))
    return n, a


def levels(n, a):
    lev = {}
    for i in range(1, n + 1):
        preds = [lev[j] for (ii, j) in a if ii == i]
        lev[i] = 1 + max(preds) if preds else 0
    return lev


for path in sys.argv[1:]:
    n, a = read(path)
    lev = levels(n, a)
    cnt = Counter(lev.values())
    depth = max(lev.values()) + 1
    print(f"{path}: stages {n}, depth {depth}, width {max(cnt.values())}, "
          f"stages per level {[cnt[k] for k in range(depth)]}")
