#!/usr/bin/env python3
"""Cross-check: the chart exported from remaining.json against realization/checks/o14_qi_Q19_b/data/regular_polys.txt
(built from the README definitions by check o14_branch2_b).  Each polynomial must agree up to a nonzero rational scalar."""
import sys
from fractions import Fraction

def read_mine(fn):
    polys, cur = {}, None
    for line in open(fn):
        if line[0] == '#':
            cur = line.split()[1]; polys[cur] = {}
        else:
            i, j, n, d = line.split(); polys[cur][(int(i), int(j))] = Fraction(int(n), int(d))
    return polys

def read_other(fn):
    out = []
    for line in open(fn):
        line = line.strip()
        if not line: continue
        P = {}
        for t in line.split(';'):
            ij, c = t.split(':'); i, j = ij.split(','); P[(int(i), int(j))] = Fraction(c)
        out.append(P)
    return out

mine = read_mine(sys.argv[1]); other = read_other(sys.argv[2])
names = ['C', 'v1', 'v2', 'v3', 'v4', 'v5']
for name, Q in zip(names, other):
    P = mine[name]
    assert set(P) == set(Q), name
    key = next(iter(P)); r = P[key] / Q[key]
    assert all(P[k] == r * Q[k] for k in P), name
    print(name, 'agrees up to the scalar', r)
scal = [mine[n][next(iter(mine[n]))] / other[i][next(iter(mine[n]))] for i, n in enumerate(names)]
print('v scalars equal:', len(set(scal[1:])) == 1)
