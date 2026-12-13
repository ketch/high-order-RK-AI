"""Moebius inversion b_I -> m_I and the flag charge sum_I m_I e_I, from the outputs of indep.c (modes D, E)."""
import sys, re
from itertools import combinations
d = {}
for line in open(sys.argv[1]):
    m = re.match(r'subset (\d+) .* moving degree (\d+)', line)
    if m: d[frozenset(map(int, m.group(1)))] = int(m.group(2))
e = {}
for line in open(sys.argv[2]):
    m = re.match(r'subset (\d+) .* e_I\(D_\*\) (-?\d+)', line)
    if m: e[frozenset(map(int, m.group(1)))] = int(m.group(2))
total = 123
subsets = [frozenset(c) for r in range(1, 6) for c in combinations(range(1, 6), r)]
for s in subsets:
    if len(s) == 1: d[s] = 0
b = {s: total - d[s] for s in subsets}
mI = {}
for s in sorted(subsets, key=len, reverse=True):
    mI[s] = b[s] - sum(mI[t] for t in subsets if t > s)
assert mI[frozenset(range(1, 6))] == 0
charge = 0
for s in subsets:
    if mI[s] and (1 in s or 5 in s):
        print(''.join(map(str, sorted(s))), 'm_I', mI[s], 'e_I', e[s], 'product', mI[s]*e[s])
        charge += mI[s]*e[s]
neg = [s for s in subsets if mI[s] < 0]
print('negative m_I:', neg)
print('flag charge', charge)
print('nonzero m_I without 1 or 5:', {''.join(map(str, sorted(s))): mI[s] for s in subsets if mI[s] and not (1 in s or 5 in s)})
