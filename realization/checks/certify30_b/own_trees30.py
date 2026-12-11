"""All rooted-tree order conditions through order P on a ball enclosure of a Runge-Kutta tableau, by spans (checker B, own code).

For a tree t = [t_1, .., t_m] let v(t) = gamma(t) Phi(t) = |t| prod_i A v(t_i) (stage vectors); the order condition of t is b.v(t) = 1.
Forest vectors p(phi) = prod_(t in phi) A v(t) carry the target 1.  Work with pairs (vector, target) in K^(s+1): products are
(x, a) * (y, b) = (x y, a b) (componentwise), which is bilinear, so every linear combination keeps the correct target.
  F_0 = <(1, 1)>,  T_k = {(k y, tau) : (y, tau) in F_(k-1)},  F_w = sum_(j=1..w) (A T_j) * F_(w-j).
The method satisfies all conditions of order k iff k b.y = tau for every (y, tau) in F_(k-1).
Bases: F_w is spanned by N >= dim F_w generic elements sum_j (A T_j r_j) * (F_(w-j) r'_j) (random integer vectors r, r'); the
rank is decided at the midpoints (complete pivoting, threshold 2^-THR after normalizing each column; the gap is printed) [N for
completeness].  Every element used is a ball enclosure of an element of F_w, and the defect k b.y - tau of EVERY generated element
is tested to contain 0 [I per element].  At order P+1 some defect must exclude 0.

usage: python3 -B own_trees30.py TABLEAU.json BITS P [perturb=i,j,eps] [THR]
  TABLEAU.json: output of own30.py (key 'tableau': A rows, b, as [midpoint, radius]) or {'A': .., 'b': ..} in the same layout.
  perturb=i,j,eps adds eps to a_ij (1-based; j = 0 means b_i): negative control, the test must fail at some order <= P.
"""
import sys, json, time, random
from fractions import Fraction as Fr
from flint import arb, arb_mat, fmpq, ctx
T0 = time.time()
def log(*a): print('[%6.0f s]' % (time.time()-T0), *a, flush=True)
TF, BITS, P = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); ctx.prec = BITS
PERT = [t[8:] for t in sys.argv[4:] if t.startswith('perturb=')]; THR = int(([t for t in sys.argv[4:] if t.isdigit()] or ['400'])[0]); ROWSCALE = 'rowscale' in sys.argv[4:]
def Q(x): x = Fr(x); return arb(fmpq(x.numerator, x.denominator))
def ball(m, r): return Q(m)+arb(0, Q(r))
D = json.load(open(TF)); D = D.get('tableau', D)
s = len(D['b']); A = [[ball(m, r) for m, r in row]+[arb(0)]*(s-len(row)) for row in D['A']]; b = [ball(m, r) for m, r in D['b']]
if PERT:
    i, j, eps = PERT[0].split(','); i, j = int(i), int(j)
    if j == 0: b[i-1] += Q(Fr(eps))
    else: A[i-1][j-1] += Q(Fr(eps))
    log('NEGATIVE CONTROL: %s + %s' % ('b_%d' % i if j == 0 else 'a_%d,%d' % (i, j), eps))
Am = arb_mat(s, s, [A[i][j] for i in range(s) for j in range(s)]); bm = arb_mat(1, s, b)
log('tableau: %d stages; largest radius %s' % (s, max(max(t.rad() for r in A for t in r), max(t.rad() for t in b)).str(3, radius=False)))
rnd = random.Random(20261211)
def cols(Mt): return [[Mt[i, j] for i in range(Mt.nrows())] for j in range(Mt.ncols())]
def normalize(c):
    m = max(abs(t.mid()) for t in c)
    if m == 0: return c
    ex = int(float((m.log()/arb(2).log()).mid().str(20, radius=False)))
    return [t*arb(2)**(-ex) for t in c]                                         # exact scaling by a power of 2
def select(C):
    """indices of a maximal independent subset of the columns C (midpoints, complete pivoting at the working precision);
    smallest accepted and largest rejected pivot (magnitudes of midpoints, so the comparisons are exact)"""
    M = [[t.mid() for t in c] for c in C]; n = len(M[0])
    if ROWSCALE:                                     # scale every coordinate (stage) by a power of 2 so that its largest entry is about 1
        for r in range(n):
            m = max(abs(c[r]) for c in M)
            if m != 0:
                sc = arb(2)**(-int(float((m.log()/arb(2).log()).mid().str(20, radius=False))))
                for c in M: c[r] = c[r]*sc
    chosen = []; rows = list(range(n)); left = list(range(len(M))); acc = None
    thr = arb(2)**(-THR)
    while left and rows:
        best = None; bv = arb(0)
        for c in left:
            for r in rows:
                v = abs(M[c][r].mid())
                if v > bv: bv, best = v, (c, r)
        if best is None or bv < thr: break
        c, r = best; chosen.append(c); acc = bv if acc is None or bv < acc else acc; left.remove(c); rows.remove(r)
        for c2 in left:
            f = (M[c2][r]/M[c][r]).mid()
            if f != 0: M[c2] = [(x-f*y).mid() for x, y in zip(M[c2], M[c])]
    rej = arb(0)
    for c in left:
        for r in rows:
            v = abs(M[c][r].mid())
            if v > rej: rej = v
    return chosen, acc, rej
F = {0: [[arb(1)]*s+[arb(1)]]}; T = {}; AT = {}; worst = {}; fail = None
def defects(k, gens):
    out = []
    for g in gens: out.append(k*sum((bi*yi for bi, yi in zip(b, g[:s])), arb(0))-g[s])
    return out
for k in range(1, P+2):
    w = k-1
    if w > 0:
        N = s+12; Cand = [[arb(0)]*(s+1) for _ in range(N)]
        for j in range(1, w+1):
            X, Yb = AT[j], F[w-j]
            R1 = arb_mat(len(X), N, [rnd.randint(-2**20, 2**20) for _ in range(len(X)*N)]); R2 = arb_mat(len(Yb), N, [rnd.randint(-2**20, 2**20) for _ in range(len(Yb)*N)])
            XM = arb_mat(s+1, len(X), [X[c][r] for r in range(s+1) for c in range(len(X))])*R1; YM = arb_mat(s+1, len(Yb), [Yb[c][r] for r in range(s+1) for c in range(len(Yb))])*R2
            for c in range(N):
                cc = Cand[c]
                for r in range(s+1): cc[r] = cc[r]+XM[r, c]*YM[r, c]
        Cand = [normalize(c) for c in Cand]; ch, acc, rej = select(Cand); F[w] = [Cand[c] for c in ch]; gens = Cand
    else:
        acc, rej = arb(1), arb(0); gens = F[0]
    dv = defects(k, gens); big = max(abs(t).abs_upper() for t in dv)
    if k <= P:
        bad = [t for t in dv if 0 not in t]
        log('order %2d: dim F_%d = %3d (pair space; smallest accepted pivot %s, largest rejected %s); all %d defects k b.y - tau contain 0: %s; largest %s' % (k, w, len(F[w]), acc.mid().str(3, radius=False), rej.mid().str(3, radius=False), len(dv), not bad, big.str(3, radius=False)))
        if bad and fail is None: fail = k
        if bad and PERT: break
    else:
        lowb = max(abs(t).abs_lower() for t in dv)
        log('order %2d: dim F_%d = %3d; largest lower bound of a defect %s: %s' % (k, w, len(F[w]), lowb.str(3, radius=False), 'some condition of order %d certainly fails' % k if lowb > 0 else 'no defect certified nonzero'))
    T[k] = [[k*t for t in g[:s]]+[g[s]] for g in F[w]]
    AT[k] = [list(cols(Am*arb_mat(s, 1, t[:s]))[0])+[t[s]] for t in T[k]]
if fail: log('RESULT: some condition of order %d fails (defect excludes 0)' % fail)
else: log('RESULT: every generated element of order <= %d is consistent (balls contain 0)' % P)
