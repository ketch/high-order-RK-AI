"""Every rooted tree separately, in ball arithmetic (python-flint arb), on the 47-stage first part written by own_pred.py.
Own tree generator and own evaluation (nothing from ballc.py or forest_random.py).

Phi'(tau): elementary weights of the stage derivatives, Phi'(leaf) = 1, Phi'([t_1..t_k]) = prod_i A Phi'(t_i) (componentwise).
Checked for every tree with n <= NMAX vertices:
  dense output of order 14 (Lemma B): B_d Phi'(tau) = n/gamma(tau) if d = n-1, else 0, d = 0..13 (B_d: k-row for the
  coefficient of t^d of y', i.e. y' = sum_d t^d B_d k mod h^15);
  mark stages s (node x_s) with stage error O(h^15): (A Phi'(tau))_s = x_s^n/gamma(tau).
A defect 'fails' if its ball excludes 0. Control: every STEP-th tree of order 15 at the mark stages (they must fail at the five
evaluation stages; the endpoint, a stage of the order-16 seed, must not).
usage: python3 -B trees_check.py OWN.json BITS NMAX STEP [perturb]      perturb: add 1e-30 to a_(41,4) (control)"""
import sys, json, time
from flint import arb, arb_mat, ctx
T0 = time.time()
D = json.load(open(sys.argv[1])); ctx.prec = int(sys.argv[2]); NMAX = int(sys.argv[3]); STEP = int(sys.argv[4]); PERT = sys.argv[5:] == ['perturb']
def ld(t): m = arb(t[0]); return arb(m.mid(), arb(t[1]).abs_upper()*arb('1.0001')+m.rad())
A = [[ld(t) for t in r] for r in D['A']]; B = [[ld(t) for t in r] for r in D['B']]; marks = [ld(t) for t in D['marks']]; MS = D['mark_stages']; n = len(A)
if PERT: A[40][3] = A[40][3]+arb('1e-30'); print('CONTROL: 1e-30 added to a_(41,4)')
AM = arb_mat([[A[i][j] if j < i else arb(0) for j in range(n)] for i in range(n)])
W = arb_mat([list(r) for r in B]+[[A[s][j] if j < s else arb(0) for j in range(n)] for s in MS])   # 14 dense rows, then the rows of the 7 mark stages
NB = len(B); NW = NB+len(MS)
# rooted trees: a tree is a sorted tuple of the ids of its children; ids are global, ordered by order
trees = {1: [()]}; ids = {(): 0}; order = [1]; gamma = [1]; lst = [()]
def multisets(total, maxid):
    """non-increasing sequences of tree ids (id <= maxid) whose orders add up to total"""
    if total == 0: yield (); return
    for i in range(maxid, -1, -1):
        o = order[i]
        if o <= total:
            for rest in multisets(total-o, i): yield (i,)+rest
for m in range(2, NMAX+2):
    trees[m] = []
    for ch in multisets(m-1, len(lst)-1):
        t = tuple(sorted(ch)); g = m
        for i in t: g *= gamma[i]
        ids[t] = len(lst); lst.append(t); order.append(m); gamma.append(g); trees[m].append(t)
print('trees by order:', [len(trees[m]) for m in range(1, NMAX+2)], '(A000081: 1 1 2 4 9 20 48 115 286 719 1842 4766 12486 32973 87811)', flush=True)
AP = {}                                    # id -> A Phi'(tree), for orders <= NMAX-1
one = [arb(1)]*n
def phi(t):
    v = one
    for i in t: v = [a*b for a, b in zip(v, AP[i])] if v is not one else list(AP[i])
    return v
xp = lambda x, k: x**k
def check(m, sel, store):
    worst = [arb(0)]*NW; bad = [0]*NW; CH = 3000
    for s0 in range(0, len(sel), CH):
        part = sel[s0:s0+CH]; P = arb_mat([[0]*len(part) for _ in range(n)])
        cols = [phi(t) for t in part]
        P = arb_mat([[cols[j][i] for j in range(len(part))] for i in range(n)])
        R = W*P
        if store: AP_ = AM*P
        for j, t in enumerate(part):
            g = gamma[ids[t]]
            for r in range(NW):
                if r < NB: ex = arb(m)/g if r == m-1 else arb(0)
                else: ex = xp(marks[r-NB], m)/g
                d = R[r, j]-ex; u = abs(d).upper()
                if u > worst[r]: worst[r] = u
                if arb(0) not in d: bad[r] += 1
            if store: AP[ids[t]] = [AP_[i, j] for i in range(n)]
    return worst, bad
tot = 0; allok = True
for m in range(1, NMAX+1):
    worst, bad = check(m, trees[m], m < NMAX); tot += len(trees[m]); allok &= sum(bad) == 0
    print('order %2d: %5d trees; dense rows: largest defect %s, failing %d; mark stages %s: largest defects %s, failing %s  [%.0f s]' % (m, len(trees[m]), max(worst[:NB], key=lambda t: t).str(3, radius=False), sum(bad[:NB]), MS, ' '.join(t.str(2, radius=False) for t in worst[NB:]), bad[NB:], time.time()-T0), flush=True)
print('ALL %d trees with at most %d vertices: every ball contains 0: %s' % (tot, NMAX, allok), flush=True)
if STEP > 0:
    m = NMAX+1
    for t in trees[NMAX]: AP[ids[t]] = None
    # A Phi' for the order-NMAX trees is needed as children of order-(NMAX+1) trees: recompute (not stored above)
    for s0 in range(0, len(trees[NMAX]), 3000):
        part = trees[NMAX][s0:s0+3000]; cols = [phi(t) for t in part]; P = arb_mat([[cols[j][i] for j in range(len(part))] for i in range(n)]); AP_ = AM*P
        for j, t in enumerate(part): AP[ids[t]] = [AP_[i, j] for i in range(n)]
    sel = trees[m][::STEP]; worst, bad = check(m, sel, False)
    print('CONTROL order %d (%d of %d trees): mark stages %s: largest defects %s, failing %s (expected: 0 at stage 1 and the endpoint (seed of order 16), many at the five evaluation stages)' % (m, len(sel), len(trees[m]), MS, ' '.join(t.str(2, radius=False) for t in worst[NB:]), bad[NB:]))
print('time %.0f s' % (time.time()-T0))
