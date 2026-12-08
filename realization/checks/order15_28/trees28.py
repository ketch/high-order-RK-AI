"""Consistency test and controls, NOT part of the proof: all rooted trees of orders 1..15, with error bounds.   python3 trees28.py tmp/tab_NAME.pkl [change I J]
A vector is (integers m_i in units 2^-B, one radius r): |exact_i - m_i| <= r.  change I J: 1e-40 is added to a_IJ (control)."""
import sys, time, pickle
from fractions import Fraction as Fr
from operator import mul
from math import log10
t0 = time.time(); n = 28; B = 900
A, b, P = pickle.load(open(sys.argv[1], 'rb')); s = P-B; ra = max((v-u) >> s for r in A+[b] for u, v in r)+2; A = [[u >> s for u, v in r] for r in A]; b = [u >> s for u, v in b]
if len(sys.argv) > 2: assert sys.argv[2] == 'change'; i, j = int(sys.argv[3]), int(sys.argv[4]); assert j < i; A[i-1][j-1] += 2**B//10**40
NA = max(sum(map(abs, r)) for r in A); Nb = sum(map(abs, b)); rows = [A[i][:i] for i in range(n)]
def err(N, r, M): return ((N*r+n*ra*(M+r)) >> B)+3
def app(u): m, r = u; return [sum(map(mul, a, m)) >> B for a in rows], err(NA, r, max(map(abs, m)))
def had(u, v): (m, r), (p, q) = u, v; return [(x*y) >> B for x, y in zip(m, p)], ((max(map(abs, m))*q+max(map(abs, p))*r+r*q) >> B)+2
one = ([1 << B]*n, 0); trees = []
def forests(m, top):
    """(gamma, product, orders >= 2 of the subtrees, all subtrees caterpillars, two subtrees of 3 vertices at one vertex) for the multisets of trees with index <= top and m vertices"""
    if m == 0: yield 1, one, (), True, False; return
    for i in range(top, -1, -1):
        o, g, v, cat, th = trees[i]
        if o <= m:
            for g2, u, cl, ct, t3 in forests(m-o, i): yield g*g2, (v if m == o else had(u, v)), (cl if o == 1 else cl+(o,)), ct and cat, t3 or th or (o == 3 and 3 in cl)
cnt = {}; big = {}
for o in range(1, 16):
    new = []
    for g, u, cl, ct, t3 in forests(o-1, len(trees)-1):
        cat = ct and len(cl) <= 1; g *= o; m, r = u; e = g*(sum(map(mul, b, m)) >> B)-(1 << B); re = g*err(Nb, r, max(map(abs, m))); bad = abs(e) > re
        for k in ('order %d' % o, 'caterpillars' if cat else 'trees with two subtrees of 7 vertices at the root' if cl == (7, 7) else 'other trees')+(('trees of order 15 with two subtrees of 3 vertices at one vertex',) if t3 and o == 15 else ()): p = cnt.setdefault(k, [0, 0]); p[0] += bad; p[1] += 1
        big[o] = max(big.get(o, 0), abs(e)+re)
        if o < 15: new.append((o, g, app(u), cat, t3))
    trees += new
L = lambda v: '0' if v == 0 else '1e%.1f' % (log10(v >> max(0, v.bit_length()-60))+(max(0, v.bit_length()-60)-B)*log10(2)); tot = [sum(v[i] for k, v in cnt.items() if k[:5] == 'order') for i in (0, 1)]
print(sys.argv[1:], '| radius of the tableau', L(ra)); print('  %d trees; residuals gamma*b.Phi - 1 that exclude 0: %d |' % (tot[1], tot[0]), '; '.join('%d of %d %s' % (*v, k) for k, v in cnt.items() if k[:5] != 'order'))
print('  excluded by order:', {k[6:]: v[0] for k, v in cnt.items() if k[:5] == 'order' and v[0]}, '| largest |residual| bound at orders <= 14: %s, at order 15: %s' % (L(max(big[o] for o in range(1, 15))), L(big[15])), '| %.0f s' % (time.time()-t0)); assert tot[1] == 141083
