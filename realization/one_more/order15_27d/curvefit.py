"""Forms of degree d in v1..v5 vanishing on the unit-scale v0 of the ends of fam.cpp (subfamily selected by the node of stage 6).
usage: python3 curvefit.py DIR SUB d p...   (SUB = 'a2': node of stage 6 = 2; 'ab': node of stage 6 = node of stage 7; 'all')"""
import sys, itertools
from endspaces import rref, nullspace
D, sub, d = sys.argv[1], sys.argv[2], int(sys.argv[3])
mons = [m for m in itertools.product(range(d + 1), repeat=5) if sum(m) == d]
for p in map(int, sys.argv[4:]):
    pts = set()
    for line in open('%s/fam_%d.txt' % (D, p)):
        a, b, c, dd, _, *v = line.split(); v = tuple(map(int, v))
        if sub == 'a2' and a != '2': continue
        if sub == 'ab' and a != b: continue
        if not any(v): continue
        pts.add(v)
    M = [[ (lambda m: eval('*'.join(['1'] + ['%d**%d' % (x, e) for x, e in zip(v, m)])))(m) % p for m in mons] for v in pts]
    N = nullspace(M, len(mons), p)
    print('p', p, 'points', len(pts), 'monomials', len(mons), 'forms vanishing:', len(N))
