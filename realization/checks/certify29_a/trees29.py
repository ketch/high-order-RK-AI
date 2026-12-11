"""Checker A of realization/certify29: order conditions of a tableau, tree by tree, own code (python-flint; own tree generator).
For every rooted tree t with at most NALL vertices: defect b.Phi(t) - 1/gamma(t), Phi(t) = product over the children u of A Phi(u).
Then random trees (random recursive trees, canonicalized) of orders NALL+1..PMAX+1, and the bushy tree of order PMAX+1.
Input: a tableau file in the layout 'a i j value', 'b i value' (midpoints, read as exact decimals: [N] test), or a json file with
balls {'A': [[[mid, rad], ...], ...], 'b': [[mid, rad], ...]} (then every defect is a ball: [I] consistency test, and a defect
whose ball excludes 0 is a certified failure).
usage: python3 -B trees29.py TABLEAU NALL PMAX [NRANDOM] [PREC] [PERTURB i,j,eps]"""
import sys, json, random, time
from fractions import Fraction as Fr
from flint import arb, arb_mat, ctx, fmpq
T0 = time.time()
def log(*a): print('[%4.0f s]' % (time.time()-T0), *a, flush=True)
fn, NALL, PMAX = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); NRAND = int(sys.argv[4]) if len(sys.argv) > 4 else 100
ctx.prec = int(sys.argv[5]) if len(sys.argv) > 5 else 1200
def q(x): x = Fr(x); return arb(fmpq(x.numerator, x.denominator))
if fn.endswith('.json'):
    J = json.load(open(fn)); s = len(J['b']); BALL = True
    ball = lambda p: q(p[0])+arb(0, q(p[1]))
    A = [[ball(J['A'][i][j]) if j < len(J['A'][i]) else arb(0) for j in range(s)] for i in range(s)]; b = [ball(t) for t in J['b']]
else:
    BALL = False; ent = {}; bb = {}
    for line in open(fn):
        t = line.split()
        if not t or t[0].startswith('#'): continue
        if t[0] == 'a': ent[(int(t[1])-1, int(t[2])-1)] = t[3]
        elif t[0] == 'b': bb[int(t[1])-1] = t[2]
    s = len(bb); A = [[q(ent[(i, j)]) if (i, j) in ent else arb(0) for j in range(s)] for i in range(s)]; b = [q(bb[i]) for i in range(s)]
assert all(A[i][j].is_zero() for i in range(s) for j in range(i, s)), 'not strictly lower triangular'
if len(sys.argv) > 6:
    i, j, eps = sys.argv[6].split(','); A[int(i)-1][int(j)-1] += q(eps); log('CONTROL: a_%s,%s changed by %s' % (i, j, eps))
log('%s: %d stages, %s; precision %d bits' % (fn.split('/')[-1], s, 'balls' if BALL else 'midpoints taken as exact', ctx.prec))
AM = arb_mat(A); BM = arb_mat([b])
# ---- rooted trees: canonical form = sorted tuple of the children's canonical forms ----
TREES = {1: [()]}
def size(t): return 1+sum(size(u) for u in t)
def gen(n):
    """all rooted trees with n vertices: multisets of subtrees with sizes summing to n-1, in nonincreasing canonical order"""
    order = [(m, i) for m in range(1, n) for i in range(len(TREES[m]))]
    out = []
    def rec(rest, maxpos, acc):
        if rest == 0: out.append(tuple(sorted(acc))); return
        for pos in range(maxpos, -1, -1):
            m, i = order[pos]
            if m <= rest: rec(rest-m, pos, acc+[TREES[m][i]])
    rec(n-1, len(order)-1, []); return out
A000081 = [1, 1, 2, 4, 9, 20, 48, 115, 286, 719, 1842, 4766, 12486, 32973, 87811]
for n in range(2, NALL+1):
    TREES[n] = gen(n); assert len(set(TREES[n])) == len(TREES[n]) == A000081[n-1], (n, len(TREES[n]))
log('trees generated: counts %s (equal to A000081)' % [len(TREES[n]) for n in range(1, NALL+1)])
MEMO = {}
def Aphi(t):
    """A Phi(t) as an s x 1 arb_mat (memoized)"""
    if t in MEMO: return MEMO[t]
    v = phi(t); r = AM*v; MEMO[t] = r; return r
def phi(t):
    v = arb_mat([[1] for _ in range(s)])
    for u in t:
        w = Aphi(u); v = arb_mat([[v[i, 0]*w[i, 0]] for i in range(s)])
    return v
def gamma(t):
    g = size(t)
    for u in t: g *= gamma(u)
    return g
def defect(t):
    """gamma(t) b.Phi(t) - 1 (relative defect)"""
    return gamma(t)*(BM*phi(t))[0, 0]-1
def report(label, D):
    mags = [abs(x).upper() for x in D]; cont = [x.contains(0) for x in D]; worst = max(mags)
    lows = [abs(x).lower() for x in D]
    if BALL: log('%s: %d trees; every defect ball contains 0: %s (failures certified: %d); largest |defect| %s; largest certified lower bound %s' % (label, len(D), all(cont), sum(not c for c in cont), arb(worst).str(3, radius=False), arb(max(lows)).str(3, radius=False)))
    else: log('%s: %d trees; largest relative defect %s' % (label, len(D), arb(worst).str(3, radius=False)))
    return worst
for n in range(1, NALL+1):
    report('all trees with %2d vertices' % n, [defect(t) for t in TREES[n]])
    if n >= 9: MEMO.clear()
log('all %d rooted trees with at most %d vertices done' % (sum(len(TREES[n]) for n in range(1, NALL+1)), NALL))
g = random.Random(2029)
def rtree(n):
    par = [None]+[g.randrange(k) for k in range(1, n)]; ch = [[] for _ in range(n)]
    for k in range(1, n): ch[par[k]].append(k)
    def canon(v): return tuple(sorted(canon(u) for u in ch[v]))
    return canon(0)
for n in range(NALL+1, PMAX+2):
    MEMO.clear(); T = list({rtree(n) for _ in range(NRAND)}); report('random trees with %2d vertices' % n, [defect(t) for t in T])
bushy = tuple([()]*PMAX); tall = ()
for _ in range(PMAX): tall = (tall,)
MEMO.clear()
for name, t in (('bushy tree (b c^%d)' % PMAX, bushy), ('tall tree (b A^%d 1)' % PMAX, tall)):
    D = defect(t); log('%s, %d vertices: relative defect %s' % (name, PMAX+1, D.str(12)))
