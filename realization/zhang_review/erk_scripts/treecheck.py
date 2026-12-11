"""Independent order check: all rooted trees through order P+1, fixed-point integer arithmetic.
Usage: python3 treecheck.py FILE S P [digits]"""
import sys
from fractions import Fraction
f, S, P = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
D = int(sys.argv[4]) if len(sys.argv) > 4 else 120
SC = 10**D
A = [[0]*S for _ in range(S)]; b = [0]*S
def fx(s):
    q = Fraction(s); return (q.numerator*SC)//q.denominator
for l in open(f):
    w = l.split()
    if not w or w[0].startswith('#'): continue
    if w[0] == 'a': A[int(w[1])-1][int(w[2])-1] = fx(w[3])
    elif w[0] == 'b': b[int(w[1])-1] = fx(w[2])
# generate trees by order: tree = sorted tuple of child ids
trees = []  # list of (order, children tuple)
byorder = {1: [0]}; trees.append((1, ()))
def multisets(total, minid, ids_by_order):
    # multisets of tree ids (nondecreasing ids) with total order = total
    if total == 0:
        yield (); return
    for tid in range(minid, len(trees)):
        o = trees[tid][0]
        if o > total: continue
        for rest in multisets(total - o, tid, ids_by_order):
            yield (tid,) + rest
for n in range(2, P+2):
    byorder[n] = []
    cur = len(trees)
    new = []
    for ms in multisets(n-1, 0, None):
        new.append((n, ms))
    for t in new:
        trees.append(t); byorder[n].append(len(trees)-1)
counts = [len(byorder[n]) for n in range(1, P+2)]
print('trees per order', counts, 'cumulative', sum(counts[:P]), sum(counts))
phi = []; Aphi = []; gam = []
for tid, (n, ch) in enumerate(trees):
    if not ch:
        v = [SC]*S; g = 1
    else:
        v = [SC]*S; g = n
        for c in ch:
            w = Aphi[c]
            v = [(x*y)//SC for x, y in zip(v, w)]
            g *= gam[c]
    phi.append(v); gam.append(g)
    av = [sum(A[i][j]*v[j] for j in range(i))//SC for i in range(S)]
    Aphi.append(av)
maxdef = {}
for tid, (n, ch) in enumerate(trees):
    val = sum(bi*x for bi, x in zip(b, phi[tid]))//SC
    d = abs(Fraction(val, SC) - Fraction(1, gam[tid]))
    maxdef[n] = max(maxdef.get(n, 0), d)
for n in range(1, P+2):
    print(n, float(maxdef[n]) if maxdef[n] > 0 else 0.0)
