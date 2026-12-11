"""Order conditions of the 89-stage tableau in ball arithmetic, on the certified enclosure of the tableau (checker B, own program,
python-flint only; it shares no code with ballc.py, forest_random.py or series_test_own.py).

Input: the tableau balls written by rerun_cert2.py (midpoints rounded to 700 digits: 1e-698 |midpoint| is added to every radius).
Part 1 [I, consistency]: every rooted tree with at most NMAX vertices, one at a time: b . Phi(t) - 1/gamma(t) is a ball that must
  contain 0 (the exact method satisfies the condition by the proof; a ball that does not contain 0 would refute the claim).
Part 2 [I per vector, N for completeness]: forests by spans, k = 0..P. S_k = span of the pairs (u(F), kappa(F)) over the forests F
  with k vertices (u(F) = product over the trees t of F of A g(t), kappa(F) = product of 1/gamma(t)); the order condition of all trees
  of order k+1 is b . u - kappa/(k+1) = 0 on S_k. Generators of S_k: (A u, kappa/k) for u in the basis of S_(k-1), and products of
  elements of S_i and S_(k-i) (all pairs of basis vectors, or N+10 random integer combinations, N = stages+1, if there are more pairs). Every generator
  is a ball vector enclosing an element of S_k of the exact method, and the defect of EVERY generator is tested (must contain 0 for
  k <= P-1). A basis of S_k is chosen among the generators by a rank test on midpoints (numerical, gap reported); only this choice
  (and the random sampling of products) is not rigorous: it decides whether the generators span S_k.
usage: python3 -B own_trees.py TABLEAU.json BITS NMAX P [perturb=I,J,EPS]   (negative control: add EPS to a_IJ, or to b_J if I = 0; 1-based)"""
import sys, json, time, random
from fractions import Fraction as Fr
from flint import arb, arb_mat, fmpq, ctx
T0 = time.time()
def log(*a): print('[%5.0f s]' % (time.time()-T0), *a, flush=True)
TF, BITS, NMAX, P = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]); ctx.prec = BITS
def Q(x): x = Fr(x); return arb(fmpq(x.numerator, x.denominator))
def ball(t): m = Fr(t[0]); return Q(m)+arb(0, Q(Fr(t[1])+abs(m)/Fr(10**698)))
TD = json.load(open(TF)); n = len(TD['b'])
Am = arb_mat(n, n)
for i, r in enumerate(TD['A']):
    assert len(r) <= n
    for j, t in enumerate(r):
        if j >= i: assert Fr(t[0]) == 0 and Fr(t[1]) == 0, 'not strictly lower triangular'
        else: Am[i, j] = ball(t)
b = [ball(t) for t in TD['b']]
if len(sys.argv) > 5:
    pi, pj, pe = sys.argv[5][8:].split(','); pi, pj = int(pi), int(pj)
    if pi == 0: b[pj-1] = b[pj-1]+Q(Fr(pe))
    else: Am[pi-1, pj-1] = Am[pi-1, pj-1]+Q(Fr(pe))
    print('NEGATIVE CONTROL: %s added to %s' % (pe, 'b_%d' % pj if pi == 0 else 'a_%d,%d' % (pi, pj)))
bm = arb_mat(1, n, b)
log('tableau: %d stages; largest radius %s' % (n, max([Am[i, j].rad() for i in range(n) for j in range(i)]+[t.rad() for t in b]).str(3, radius=False)))
# ---------------- part 1: all trees with <= NMAX vertices
trees = {1: [()]}            # a tree = sorted tuple of (order, index) of its children
gam = {(1, 0): Fr(1)}; G = {(1, 0): arb_mat(n, 1, [arb(1)]*n)}; AG = {}
def forests(w, maxkey):
    """multisets of trees of total weight w, as non-increasing tuples of keys (order, index) <= maxkey"""
    if w == 0: yield (); return
    for o in range(min(w, maxkey[0]), 0, -1):
        top = len(trees[o])-1 if o < maxkey[0] else maxkey[1]
        for i in range(top, -1, -1):
            for rest in forests(w-o, (o, i)): yield ((o, i),)+rest
COUNT = [0, 1, 1, 2, 4, 9, 20, 48, 115, 286, 719, 1842, 4766, 12486, 32973, 87811]
worst = {}; cnt = 0
for o in range(1, NMAX+1):
    if o > 1:
        trees[o] = list(forests(o-1, (o-1, len(trees[o-1])-1))); assert len(trees[o]) == COUNT[o], (o, len(trees[o]))
        for key in [(o-1, i) for i in range(len(trees[o-1]))]: AG[key] = Am*G[key]
    vals = []
    for i, ch in enumerate(trees[o]):
        if o > 1:
            v = [arb(1)]*n; g = Fr(o)
            for k in ch:
                if k not in AG: AG[k] = Am*G[k]
                v = [x*AG[k][s, 0] for s, x in enumerate(v)]; g *= gam[k]
            G[(o, i)] = arb_mat(n, 1, v); gam[(o, i)] = g
        dfx = (bm*G[(o, i)])[0, 0]-1/Q(gam[(o, i)]); cnt += 1
        if 0 not in dfx: raise ArithmeticError('tree %s of order %d: defect %s does not contain 0' % (ch, o, dfx.str(5)))
        vals.append(dfx)
    worst[o] = max(abs(t).abs_upper() for t in vals)
    log('order %2d: %6d trees, every defect contains 0; largest |defect| <= %s' % (o, len(trees[o]), worst[o].str(3, radius=False)))
log('part 1: %d trees with <= %d vertices checked one by one' % (cnt, NMAX))
del G, AG
# ---------------- part 2: spans
rnd = random.Random(2026)
N = n+1
def defect(u, kap, k): return (bm*u)[0, 0]-kap/(k+1)
basis = {0: [(arb_mat(n, 1, [arb(1)]*n), arb(1))]}
d0 = defect(*basis[0][0], 0); assert 0 in d0
summary = []
for k in range(1, P+1):
    gens = [(Am*u, kap/k) for u, kap in basis[k-1]]
    for i in range(1, k//2+1):
        Bi, Bj = basis[i], basis[k-i]
        if len(Bi)*len(Bj) <= N+10: pairs = [(p, q) for p in Bi for q in Bj]
        else:
            pairs = []
            for _ in range(N+10):
                ci = [rnd.randint(-9, 9) for _ in Bi]; cj = [rnd.randint(-9, 9) for _ in Bj]
                u = sum((p[0]*arb(c) for p, c in zip(Bi, ci) if c), arb_mat(n, 1)); ku = sum((p[1]*c for p, c in zip(Bi, ci)), arb(0))
                v = sum((q[0]*arb(c) for q, c in zip(Bj, cj) if c), arb_mat(n, 1)); kv = sum((q[1]*c for q, c in zip(Bj, cj)), arb(0))
                pairs.append(((u, ku), (v, kv)))
        for (u, ku), (v, kv) in pairs: gens.append((arb_mat(n, 1, [u[s, 0]*v[s, 0] for s in range(n)]), ku*kv))
    # defects of all generators
    ds = [defect(u, kap, k) for u, kap in gens]; contain = all(0 in t for t in ds); big = max(abs(t).abs_upper() for t in ds); lowb = max(abs(t).abs_lower() for t in ds)
    if k <= P-1 and not contain: raise ArithmeticError('order %d: a generator defect does not contain 0 (largest lower bound %s)' % (k+1, lowb.str(3, radius=False)))
    # basis: greedy rank test on midpoints (incremental modified Gram-Schmidt with a running orthonormal basis), relative threshold 2^-400
    Qb = []; chosen = []; acc = None; rej = None; ctx.prec = 800
    order = sorted(range(len(gens)), key=lambda t: t)
    for idx in order:
        u, kap = gens[idx]; v = arb_mat(N, 1, [+u[s, 0].mid() for s in range(n)]+[+kap.mid()])
        nrm0 = sum((v[s, 0]*v[s, 0] for s in range(N)), arb(0)).mid().sqrt().mid()
        if nrm0.is_zero(): continue
        v = v*(1/nrm0)
        for _ in range(2):
            for q in Qb: v = v-q*((q.transpose()*v)[0, 0].mid())
            v = v.mid()
        r = sum((v[s, 0]*v[s, 0] for s in range(N)), arb(0)).mid().sqrt().mid(); lr = float(r.log().mid().str(10, radius=False))/0.6931471805599453 if not r.is_zero() else -1e9
        if lr > -400:
            Qb.append((v*(1/r)).mid()); chosen.append(gens[idx]); acc = lr if acc is None or lr < acc else acc
        else: rej = lr if rej is None or lr > rej else rej
        if len(Qb) == N: break
    basis[k] = chosen; ctx.prec = BITS
    summary.append((k+1, len(gens), len(chosen), contain, big, lowb, acc, rej))
    log('order %2d: %5d generators, dim S_%d = %2d; all defects contain 0: %s; largest |defect| <= %s; largest lower bound %s; log2 of smallest accepted / largest rejected residual: %s / %s'
        % (k+1, len(gens), k, len(chosen), contain, big.str(3, radius=False), lowb.str(3, radius=False), '%.0f' % acc if acc is not None else '-', '%.0f' % rej if rej is not None else '-'))
log('done')
