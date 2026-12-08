"""Classical order of a tableau: all rooted trees order by order (independent of the construction), integers scaled by 2^260.
python3 trees.py file maxorder"""
import sys
from fractions import Fraction as Fr
from functools import lru_cache
B = 260; ONE = 1 << B; a, b = {}, {}
def rd(t): q = Fr(t); return (q.numerator*ONE)//q.denominator
for l in open(sys.argv[1]):
    w = l.split()
    if w and w[0] == 'a': a[int(w[1]), int(w[2])] = rd(w[3])
    elif w and w[0] == 'b': b[int(w[1])] = rd(w[2])
n = max(b); R = [[(j-1, a[i, j]) for j in range(1, i) if a.get((i, j))] for i in range(1, n+1)]; bb = [b[i] for i in range(1, n+1)]; pm = int(sys.argv[2])
# a tree of order m = multiset of subtrees; T[m] = list of (A*Phi, gamma-inverse density of the tree as integer gamma, caterpillar flag)
T = {}; cnt = {1: 1, 2: 1, 3: 2, 4: 4, 5: 9, 6: 20, 7: 48, 8: 115, 9: 286, 10: 719, 11: 1842, 12: 4766}
for m in range(1, pm+1):
    res = []; worst = [0, 0]; bad = [0, 0]
    def rec(left, size, idx, phi, gam, cat, big):
        if left == 0: res.append((phi, gam*m, cat)); return
        for s in range(min(size, left), 0, -1):
            for k in range(idx if s == size else len(T[s])-1, -1, -1):
                q, g, ct = T[s][k]; nb = big+(s > 1)
                rec(left-s, s, k, [(x*y) >> B for x, y in zip(phi, q)], gam*g, cat and ct and nb <= 1, nb)
    rec(m-1, m-1, len(T[m-1])-1 if m > 1 else 0, [ONE]*n, 1, True, 0); assert len(res) == cnt[m], len(res)
    for phi, g, ct in res:
        e = abs(g*(sum(x*y for x, y in zip(bb, phi)) >> B)-ONE); k = 0 if ct else 1; worst[k] = max(worst[k], e); bad[k] += e > ONE >> 100
    print('order', m, 'trees', len(res), 'caterpillar-type failing', bad[0], 'max %.1e' % (worst[0]/ONE), '| other trees failing', bad[1], 'max %.1e' % (worst[1]/ONE), flush=True)
    T[m] = [([sum(x*phi[j] for j, x in r) >> B for r in R], g, ct) for phi, g, ct in res]
