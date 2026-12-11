#!/usr/bin/env python3
"""Compare the per-tree files (*_trees.txt) of two chk33.py runs on the same trees (check A).

Prints per order: number of common trees, max |delta_1|, max |delta_2|, and max |delta_1 - delta_2| / |delta_2|.
Usage: cmp33.py RUN1_trees.txt RUN2_trees.txt
"""
import sys


def load(f):
    d = {}
    for line in open(f):
        if line.startswith('#'):
            continue
        p = line.split()
        d[p[4]] = (int(p[0]), float(p[1]))
    return d


A, B = load(sys.argv[1]), load(sys.argv[2])
common = set(A) & set(B)
byo = {}
for t in common:
    o = A[t][0]
    byo.setdefault(o, []).append((A[t][1], B[t][1]))
print('%s vs %s: %d common trees' % (sys.argv[1], sys.argv[2], len(common)))
print('order  trees  max|d1|    max|d2|    max|d1-d2|  max|d1-d2|/|d2|')
for o in sorted(byo):
    L = byo[o]
    rel = max(abs(x - y) / abs(y) if y != 0 else float('inf') for x, y in L)
    ab = max(abs(x - y) for x, y in L)
    print('%3d   %5d   %.2e   %.2e   %.2e    %.2e' % (o, len(L), max(abs(x) for x, _ in L), max(abs(y) for _, y in L), ab, rel))
