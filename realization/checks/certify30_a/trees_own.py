"""Checker A of realization/certify30: own tree tests of the exported tableau (../../../search/solutions/s100_p30_certify30.txt, 100 stages, midpoints, 150 digits).
Own code (python-flint arb only).

1. [N, computed rigorously for the midpoint tableau] every rooted tree with at most NMAX vertices, one by one:
   defect b.Phi(t) - 1/gamma(t), the tableau entries taken as the exact decimals of the file. Counts checked against A000081.
2. [N] random trees of each order NMAX+1..32 (COUNT per order): relative defect gamma(t) b.Phi(t) - 1.
3. [I] the bushy tree of order 31: every entry of the file is a ball of radius 1e-149 max(1,|v|) + 1e-260, which contains the
   certified tableau (150 significant digits of the midpoints; certified radius 4.37e-264 per NOTES); 31 b c^30 - 1 in balls.
   Same ball test for the bushy trees of orders 1..30 (must contain 0) and for the tall tree b A^(k-1) 1 (k = 1..31).
4. distance to the stored method erk30_100_a.txt (removed 2026-12-12; kept copy `search/solutions/s100_p30_certify30.txt`; see realization/cleanup/METHODS.md) (relative to max(1,|a|)).
usage: python3 trees_own.py tableau.txt erk30_100_a.txt NMAX COUNT   (env BITS, default 800)"""
import sys, os, time, random
from flint import arb, arb_mat, ctx
T0 = time.time()
def log(*a): print('[%5.0f s]' % (time.time()-T0), *a, flush=True)
BITS = int(os.environ.get('BITS', '800')); ctx.prec = BITS
fn, fstored, NMAX, COUNT = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
def read(fn):
    A = {}; b = {}
    for line in open(fn):
        t = line.split()
        if not t or t[0].startswith('#'): continue
        if t[0] == 'a': A[(int(t[1])-1, int(t[2])-1)] = t[3]
        elif t[0] == 'b': b[int(t[1])-1] = t[2]
    return A, b
As, bs = read(fn); S = len(bs); assert all(j < i < S for i, j in As)
log('tableau: %d stages, %d nonzero a_ij; BITS %d' % (S, len(As), BITS))
A = [[arb(As[(i, j)]) if (i, j) in As else arb(0) for j in range(S)] for i in range(S)]; b = [arb(bs[i]) for i in range(S)]
assert all(x.rad() < arb('1e-200')*max(arb(1), abs(x).upper()) for r in A for x in r)
AM = arb_mat(A); bM = arb_mat([b])
# 4. distance to the stored method
Ast, bst = read(fstored); worst = arb(0)
for i in range(S):
    for j in range(S):
        x = A[i][j]; y = arb(Ast[(i, j)]) if (i, j) in Ast else arb(0); d = abs(x-y)/max(arb(1), abs(y).upper()); worst = max(worst, d.upper())
for i in range(S): y = arb(bst[i]); worst = max(worst, (abs(b[i]-y)/max(arb(1), abs(y).upper())).upper())
log('largest distance to %s relative to max(1,|a|): %s' % (os.path.basename(fstored), worst.str(3, radius=False)))
# 1. all trees through NMAX vertices
A000081 = [0, 1, 1, 2, 4, 9, 20, 48, 115, 286, 719, 1842, 4766, 12486, 32973, 87811, 235381, 634847, 1721159]
ones = [arb(1)]*S
trees = []                      # (n, children ids tuple, gamma)
AV = []                         # A Phi(t) as python lists (only for trees used as children)
bysize = {}
def multisets(total, maxid):
    """multisets of tree ids (non-increasing ids <= maxid) whose sizes add to total"""
    if total == 0: yield (); return
    for tid in range(maxid, -1, -1):
        n = trees[tid][0]
        if n <= total:
            for rest in multisets(total-n, tid): yield (tid,)+rest
worst = {}; wrel = {}
for n in range(1, NMAX+1):
    ids = []
    if n == 1: cand = [()]
    else: cand = list(multisets(n-1, len(trees)-1))
    for ch in cand:
        g = n
        for c in ch: g *= trees[c][2]
        phi = ones
        for c in ch: phi = [p*q for p, q in zip(phi, AV[c])]
        dfc = sum((x*y for x, y in zip(b, phi)), arb(0))-arb(1)/g
        tid = len(trees); trees.append((n, ch, g)); ids.append(tid)
        worst[n] = max(worst.get(n, arb(0)), abs(dfc).upper()); wrel[n] = max(wrel.get(n, arb(0)), (abs(dfc)*g).upper())
        if n < NMAX: AV.append([x for x in (AM*arb_mat(S, 1, phi)).entries()])
        else: AV.append(None)
    bysize[n] = ids
    log('n = %2d vertices: %6d trees (A000081: %d); largest |b Phi - 1/gamma| %s, largest |gamma b Phi - 1| %s' % (n, len(ids), A000081[n], worst[n].str(3, radius=False), wrel[n].str(3, radius=False)))
    assert len(ids) == A000081[n]
log('all %d rooted trees with at most %d vertices tested' % (len(trees), NMAX))
# 2. random trees of orders NMAX+1..32
rg = random.Random(1)
def rand_tree(n):
    """random rooted tree with n vertices (random recursive attachment), as nested tuples"""
    par = [None]+[rg.randrange(i) if rg.random() < .5 else max(0, i-1-rg.randrange(min(i, 3))) for i in range(1, n)]
    kids = [[] for _ in range(n)]
    for i in range(1, n): kids[par[i]].append(i)
    def build(v): return tuple(sorted((build(c) for c in kids[v]), key=repr))
    return build(0)
def phi_gamma(t):
    ph = ones; g = 1; nv = 1
    for c in t:
        p, gc, nc = phi_gamma(c); v = (AM*arb_mat(S, 1, p)).entries(); ph = [x*y for x, y in zip(ph, v)]; g *= gc; nv += nc
    return ph, g*nv, nv
for n in range(NMAX+1, 33):
    w = arb(0); mn = None; seen = set()
    for _ in range(COUNT):
        t = rand_tree(n); seen.add(t); ph, g, nv = phi_gamma(t); assert nv == n
        r = abs(g*sum((x*y for x, y in zip(b, ph)), arb(0))-1); w = max(w, r.upper()); mn = r.lower() if mn is None else min(mn, r.lower())
    log('order %d: %d random trees (%d distinct): largest relative defect |gamma b Phi - 1| %s, smallest %s' % (n, COUNT, len(seen), w.str(3, radius=False), mn.str(3, radius=False)))
# 3. ball test of bushy and tall trees on balls that contain the certified tableau
ctx.prec = BITS
def bl(s): x = arb(s); return x+(arb('1e-149')*max(arb(1), abs(x).upper())+arb('1e-260'))*arb(0, 1)
AB = [[bl(As[(i, j)]) if (i, j) in As else arb(0) for j in range(S)] for i in range(S)]; bB = [bl(bs[i]) for i in range(S)]
c = [sum(r, arb(0)) for r in AB]; pw = [arb(1)]*S; v = [arb(1)]*S; ABM = arb_mat(AB); fact = 1
for k in range(31):                                  # order k+1: bushy tree (k+1) b c^k = 1, tall tree (k+1)! b A^k 1 = 1
    fact *= (k+1)
    bushy = (k+1)*sum((x*y for x, y in zip(bB, pw)), arb(0))-1; tall = fact*sum((x*y for x, y in zip(bB, v)), arb(0))-1
    log('[I] order %2d: (k+1) b c^k - 1 = %s (%s); (k+1)! b A^k 1 - 1 = %s (%s)' % (k+1, bushy.str(12), 'contains 0' if bushy.contains(0) else 'NONZERO', tall.str(5), 'contains 0' if tall.contains(0) else 'NONZERO'))
    if k < 30: assert bushy.contains(0) and tall.contains(0)
    pw = [x*y for x, y in zip(pw, c)]; v = (ABM*arb_mat(S, 1, v)).entries()
log('done')
