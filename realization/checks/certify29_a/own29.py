"""Checker A of realization/certify29: an own certificate of the second part of the order-29 method (94 stages), with an own
formulation and own code (python-flint only; nothing from ballc.py, cert2.py or opening.py is imported or copied).

Formulation ("lifted"): the fit coefficients are unknowns, so no fit minors are frozen.
  Unknowns: d, a, x_1..x_I, and for each new stage k (order o_k) its node y_k and moments f_k[0..o_k] (cert2's 327 coordinates,
  with cert2's normalization of the stored functionals, so that its box can be compared), plus
  wJ_k[l], wS_k[l] (one per functional of the list L_k = L(o_k - 1)), c0[l], c1[l] (one per functional of L(e)), and for
  i = 2..I-1 ci[l] (functionals of L(e)) and ci'[j] (psi_1..psi_(i-1)).
  Equations (Lemma A of BUILD for a linear system):
    f_k[m+1]/(m+1) = sum_l wJ_k[l] L_l[m]               m = 0..o_k-1        (f_k J lies in span L_k on P_(o_k-1))
    f_k[m+1] - y_k f_k[m] = sum_l wS_k[l] L_l[m]         m = 0..o_k-1, m not in S_k  (Lemma D leaves out the monomials S_k)
    psi_0[m] = sum_l c0[l] L_l[m],  psi_1[m+1]/(m+1) = sum_l c1[l] L_l[m],
    psi_i[m+1]/(m+1) = sum_l ci[l] L_l[m] + sum_(j<i) ci'[j] psi_j[m]   (i = 2..I-1),   m = 0..e, L = L(e).
  Lists (own choice): opening rows of order >= j, an independent subset chosen greedily with the row of order 9 first (cert2 leaves
  that row out), plus every earlier new stage of order >= j.
  S_k (own choice): rows of the matrix of the coefficients of J g, g in a basis of U(o_k - 2), chosen by complete pivoting.
Slice: MODE "theirs": cert2's fixed coordinates with the exact decimal values of its box.json; MODE "own:PREV.json": own choice of
the fixed coordinates (greedy column pivoting after projecting out the lifted columns), values = PREV zero rounded to 60 digits.
Krawczyk test (own code), marks and fixed values as balls. Afterwards on the box: Lemma-D minors, the linear system of the second
part by Lemma A (every division certified), all words of length <= 14 for every row, the front, (H1)-(H3).
usage: python3 -B own29.py SECOND.json OPENING.json MARKS.json CERTBOX.json MODE OUT.json [BOX] [controls]"""
import sys, json, time, random
from fractions import Fraction as Fr
from flint import arb, arb_mat, ctx, fmpq
T0 = time.time()
def log(*a): print('[%4.0f s]' % (time.time()-T0), *a, flush=True)
PREC = 1600; ctx.prec = PREC
SEC, OPEN, MARKS, CBOX, MODE, OUT = sys.argv[1:7]; RBOX = sys.argv[7] if len(sys.argv) > 7 and sys.argv[7] != 'controls' else '1e-200'
CONTROLS = sys.argv[-1] == 'controls'
def q(x): x = Fr(x); return arb(fmpq(x.numerator, x.denominator))           # ball containing the rational x
ZERO = arb(0); ONE = arb(1)
def has0(t): return t.contains(ZERO)
def mag(t): return abs(t).upper() if isinstance(t, arb) else abs(t.v).upper()
def fmt(t, n=3): return arb(t).str(n, radius=False)

# ---------------- sparse forward-mode derivatives ----------------
class D:
    __slots__ = ('v', 'g')
    def __init__(s, v, g=None): s.v = v; s.g = g if g is not None else {}
    def __add__(s, o):
        if isinstance(o, D):
            g = dict(s.g)
            for k, t in o.g.items(): g[k] = g[k]+t if k in g else t
            return D(s.v+o.v, g)
        return D(s.v+o, s.g)
    __radd__ = __add__
    def __neg__(s): return D(-s.v, {k: -t for k, t in s.g.items()})
    def __sub__(s, o): return s+(-o)
    def __rsub__(s, o): return (-s)+o
    def __mul__(s, o):
        if isinstance(o, D):
            g = {k: t*o.v for k, t in s.g.items()}
            for k, t in o.g.items(): g[k] = g[k]+s.v*t if k in g else s.v*t
            return D(s.v*o.v, g)
        return D(s.v*o, {k: t*o for k, t in s.g.items()})
    __rmul__ = __mul__
    def inv(s):
        if has0(s.v): raise ZeroDivisionError('division by a ball containing 0')
        w = 1/s.v; w2 = -w*w; return D(w, {k: t*w2 for k, t in s.g.items()})
def val(t): return t.v if isinstance(t, D) else t

# ---------------- data ----------------
DS = json.load(open(SEC)); O = json.load(open(OPEN)); MK = json.load(open(MARKS)); CB = json.load(open(CBOX))
e, I_, K_ = DS['e'], DS['I'], DS['K']; ORD = [s[0] for s in DS['stages']]; NST = len(ORD); n0 = K_+1; NG = n0+1-I_
assert DS['op'] == 5 and len(DS['x']) == I_ and len(DS['marks']) == NG-1
log('second part: e = %d, I = %d, K = %d, %d new stages of orders %s; %d marks' % (e, I_, K_, NST, ORD, NG))
# marks: balls [mid +- 1.0001 rad] around the exact decimal midpoints of the first part's file
RAT = [q(m)+arb(0, q(r)*q('1.0001')) for m, r in MK['ratios']]; assert len(RAT) == NG-2
log('mark ratios: %s; radii up to %s' % ([fmt(t, 8) for t in RAT], fmt(max(t.rad() for t in RAT))))
# the root k of 216k^5 - 738k^4 + 723k^3 + 72k^2 - 346k + 48 near 0.1493, by an interval Newton step (unique root in the ball)
QU = [48, -346, 72, 723, -738, 216]
def pol(c, x):
    r = ZERO
    for t in reversed(c): r = r*x+t
    return r
dQU = [i*c for i, c in enumerate(QU)][1:]; km = arb('0.1493')
for _ in range(12): km = (km-pol(QU, km)/pol(dQU, km)).mid()
KB = arb(km, arb('1e-300')); NK = km-pol(QU, km)/pol(dQU, KB)
assert KB.contains(NK) and not has0(pol(dQU, KB)); KK = NK
log('k = %s (interval Newton: unique root in a ball of radius 1e-300, image radius %s)' % (KK.str(30), fmt(KK.rad())))
def qk(l): return sum((q(c)*KK**i for i, c in enumerate(l)), ZERO)
DISC = qk(O['disc'][0]); assert not O['disc'][1] and DISC > 0; RT = DISC.sqrt()
def cv(t): return qk(t[0])+RT*qk(t[1])
oA = [[cv(t) for t in r][:i] for i, r in enumerate(O['A'])]; oc = [cv(t) for t in O['c']]; oz = [cv(t) for t in O['z']]
orow = [(o, [cv(t) for t in f], [cv(t) for t in r]) for o, f, r in O['rows']]; NOP = len(oc)
log('opening: %d stages, rows of orders %s, swap %s' % (NOP, [o for o, f, r in orow], O.get('swap')))
assert orow[0][0] == 99 and all(abs(orow[0][1][i]-(1 if i == 0 else 0)).upper() == 0 for i in range(len(orow[0][1])))

# ---------------- own choice of independent opening rows ----------------
def mpoint(t): return arb(t.mid())
def rank_select(vecs, tol=arb('1e-40')):
    """greedy Gram-Schmidt on midpoints: indices of vectors that increase the rank (numerical choice only)"""
    ctx.prec = 400; basis = []; chosen = []
    for idx, v in enumerate(vecs):
        w = [mpoint(t) for t in v]; nv = sum((t*t for t in w), ZERO).sqrt()
        for b in basis: s = sum((x*y for x, y in zip(w, b)), ZERO); w = [x-s*y for x, y in zip(w, b)]
        nw = sum((t*t for t in w), ZERO).sqrt()
        if nw > tol*nv: basis.append([t/nw for t in w]); chosen.append(idx)
    ctx.prec = PREC; return chosen
BASE = {}
for j in range(7, e+3):
    cand = sorted([r for r in orow if r[0] >= j], key=lambda r: -r[0])        # E_0 (99), then 9, 8, 8, 8, 7, 7
    ch = rank_select([r[1][:j+1] for r in cand]); BASE[j] = [cand[i] for i in ch]
    left = [cand[i] for i in range(len(cand)) if i not in ch]
    M = arb_mat([[r[1][i] for r in BASE[j]] for i in range(j+1)])          # (j+1) x m
    # certify independence: a regular m x m minor (rows by rank_select on the transpose)
    rows = rank_select([[M[i, l] for l in range(M.ncols())] for i in range(j+1)])[:M.ncols()]
    Mi = arb_mat([[M[i, l] for l in range(M.ncols())] for i in rows]); dt = Mi.det(); assert not has0(dt)
    res = []
    for r in left:   # consistency: the rows left out lie in the span on P_j (proved exactly by exact_opening.py)
        w = Mi.solve(arb_mat([[r[1][i]] for i in rows])); res += [sum((M[i, l]*w[l, 0] for l in range(M.ncols())), ZERO)-r[1][i] for i in range(j+1)]
    if j <= 9 or j == e: log('BASE[%d]: orders %s (left out: orders %s); minor det %s; left-out rows in the span, residuals contain 0: %s (<= %s)' % (j, [r[0] for r in BASE[j]], [r[0] for r in left], dt.str(5), all(has0(t) for t in res), fmt(max([mag(t) for t in res], default=ZERO))))

# ---------------- coordinates ----------------
NM = ['d', 'a']+['x%d' % (i+1) for i in range(I_)]
for k, o in enumerate(ORD): NM += ['y%d' % (k+1)]+['f%d[%d]' % (k+1, i) for i in range(o+1)]
NORIG = len(NM)
def Lidx(k, j): return [('o', r) for r in BASE[j]]+[('n', l) for l in range(k) if ORD[l] >= j]
LST = [Lidx(k, o-1) for k, o in enumerate(ORD)]; LE = Lidx(NST, e)
for k in range(NST): NM += ['wJ%d[%d]' % (k+1, l) for l in range(len(LST[k]))]+['wS%d[%d]' % (k+1, l) for l in range(len(LST[k]))]
NM += ['c0[%d]' % l for l in range(len(LE))]+['c1[%d]' % l for l in range(len(LE))]
for i in range(2, I_):
    if len(LE)+i-1 >= e+1: break
    NM += ['c%d[%d]' % (i, l) for l in range(len(LE)+i-1)]
IX = {n: i for i, n in enumerate(NM)}; NV = len(NM)
log('coordinates: %d (%d original + %d fit coefficients)' % (NV, NORIG, NV-NORIG))

def norm_f(f):
    f = [Fr(t) for t in f]; m = abs(max(f, key=lambda t: abs(float(t)))); return [t/m for t in f]
def stored_point():
    v = [Fr(DS['d']), Fr(DS['marks'][0])]+[Fr(t) for t in DS['x']]
    for o, y, f in DS['stages']: v += [Fr(y)]+norm_f(f)
    return [arb(q(t).mid()) for t in v]

# ---------------- the system ----------------
def psis(d, a, xs):
    N = e+I_+4; marks = [ZERO, a]+[a*t for t in RAT]; w = [ONE]
    for m in marks:                       # multiply by (1 - m - t)
        c0 = 1-m; nw = [None]*(len(w)+1)
        for i in range(len(w)+1):
            t = None
            if i < len(w): t = w[i]*c0
            if i >= 1: t = (-w[i-1]) if t is None else t-w[i-1]
            nw[i] = t
        w = nw
    di = d.inv() if isinstance(d, D) else 1/d; f = []; p = ONE
    for k in range(N):
        mom = sum((c*q(Fr(1, j+k+1)) for j, c in enumerate(w)), ZERO); f.append(mom*p); p = p*di
    out = [f]
    for x in reversed(xs): f = [f[i+1]-x*f[i] for i in range(len(f)-1)]; out.insert(0, f)
    return out
def unpack(v):
    d, a = v[0], v[1]; xs = v[2:2+I_]; k = 2+I_; st = []
    for o in ORD: st.append((v[k], v[k+1:k+2+o])); k += o+2
    return d, a, xs, st
def functional(item, st):
    kind, r = item; return r[1] if kind == 'o' else st[r][1]
SK = {}
def system(v):
    d, a, xs, st = unpack(v); eq = []
    for k, o in enumerate(ORD):
        y, f = st[k]; L = [functional(it, st) for it in LST[k]]; m = len(L)
        wJ = [v[IX['wJ%d[%d]' % (k+1, l)]] for l in range(m)]; wS = [v[IX['wS%d[%d]' % (k+1, l)]] for l in range(m)]
        for i in range(o): eq.append(f[i+1]*q(Fr(1, i+1))-sum((wJ[l]*L[l][i] for l in range(m)), ZERO))
        for i in range(o):
            if i not in SK.get(k, ()): eq.append(f[i+1]-y*f[i]-sum((wS[l]*L[l][i] for l in range(m)), ZERO))
    ps = psis(d, a, xs); L = [functional(it, st) for it in LE]; m = len(L)
    c0 = [v[IX['c0[%d]' % l]] for l in range(m)]; c1 = [v[IX['c1[%d]' % l]] for l in range(m)]
    for i in range(e+1): eq.append(ps[0][i]-sum((c0[l]*L[l][i] for l in range(m)), ZERO))
    for i in range(e+1): eq.append(ps[1][i+1]*q(Fr(1, i+1))-sum((c1[l]*L[l][i] for l in range(m)), ZERO))
    for j in range(2, I_):
        if m+j-1 >= e+1: break
        c = [v[IX['c%d[%d]' % (j, l)]] for l in range(m+j-1)]; LL = L+[ps[jj] for jj in range(1, j)]
        for i in range(e+1): eq.append(ps[j][i+1]*q(Fr(1, i+1))-sum((c[l]*LL[l][i] for l in range(m+j-1)), ZERO))
    return eq
def evaluate(vals, active):
    """vals: list of arb (all NV coordinates); active: list of indices with derivatives. Returns (F values, Jacobian rows as dicts)"""
    v = list(vals)
    for col, i in enumerate(active): v[i] = D(vals[i], {col: ONE})
    out = system(v); return [val(t) for t in out], [t.g if isinstance(t, D) else {} for t in out]
def tomat(rows, n): M = arb_mat(len(rows), n); [M.__setitem__((i, j), t) for i, r in enumerate(rows) for j, t in r.items()]; return M

# ---------------- start: stored zero (or previous zero), fit coefficients by normal equations ----------------
if MODE == 'theirs':
    V = stored_point()
else:
    PREV = json.load(open(MODE.split(':', 1)[1])); V = [arb(q(PREV['zero'][n][0]).mid()) for n in NM[:NORIG]]
V += [ZERO]*(NV-NORIG)
def fit_start(V):
    d, a, xs, st = unpack(V[:NORIG]); ps = psis(d, a, xs)
    def ls(L, tg, names):
        M = arb_mat([[t[i] for t in L] for i in range(len(tg))]); b = arb_mat([[t] for t in tg]); Mt = M.transpose()
        w = (Mt*M).solve(Mt*b, algorithm='approx')
        for l, n in enumerate(names): V[IX[n]] = arb(w[l, 0].mid())
    for k, o in enumerate(ORD):
        y, f = st[k]; L = [functional(it, st) for it in LST[k]]
        ls(L, [f[i+1]/(i+1) for i in range(o)], ['wJ%d[%d]' % (k+1, l) for l in range(len(L))])
        ls(L, [f[i+1]-y*f[i] for i in range(o)], ['wS%d[%d]' % (k+1, l) for l in range(len(L))])
    L = [functional(it, st) for it in LE]; m = len(L)
    ls(L, ps[0][:e+1], ['c0[%d]' % l for l in range(m)]); ls(L, [ps[1][i+1]/(i+1) for i in range(e+1)], ['c1[%d]' % l for l in range(m)])
    for j in range(2, I_):
        if m+j-1 >= e+1: break
        ls(L+[ps[jj] for jj in range(1, j)], [ps[j][i+1]/(i+1) for i in range(e+1)], ['c%d[%d]' % (j, l) for l in range(m+j-1)])
fit_start(V)
# Lemma D: own choice of the left-out monomials S_k (complete pivoting on the coefficients of J g, g in a basis of U(o-2))
def kernel_basis(L, j, piv=None):
    """basis of {g in P_j : nu(g) = 0 for nu in L}: one vector per free monomial; pivot monomials by complete pivoting on midpoints
    unless given. Certified solve (arb_mat.solve raises if the minor is not regular)."""
    m = len(L); M = [[L[l][i] for i in range(j+1)] for l in range(m)]
    if piv is None:
        T = [[mpoint(t) for t in r] for r in M]; piv = []; rowsleft = list(range(m))
        for _ in range(m):
            bi, bj = max(((i, jj) for i in rowsleft for jj in range(j+1) if jj not in piv), key=lambda p: abs(T[p[0]][p[1]]).upper())
            piv.append(bj); rowsleft.remove(bi); p = T[bi][bj]
            for i in rowsleft: f = T[i][bj]/p; T[i] = [mpoint(x-f*y) for x, y in zip(T[i], T[bi])]
    free = [i for i in range(j+1) if i not in piv]
    W = arb_mat([[M[l][i] for i in piv] for l in range(m)]).solve(arb_mat([[-M[l][i] for i in free] for l in range(m)]))
    out = []
    for c, i0 in enumerate(free):
        g = [ZERO]*(j+1); g[i0] = ONE
        for r, i in enumerate(piv): g[i] = W[r, c]
        out.append(g)
    return out, piv
def Jpoly(g): return [ZERO]+[t*q(Fr(1, i+1)) for i, t in enumerate(g)]
KPIV = {}
def lemmaD_matrix(k, st, frozen):
    o = ORD[k]; L = [functional(it, st) for it in Lidx(k, o-2)]
    G, piv = kernel_basis(L, o-2, KPIV.get(k) if frozen else None); KPIV[k] = piv
    return [Jpoly(g) for g in G]          # each of length o (coefficients of s^0..s^(o-1))
d_, a_, xs_, st_ = unpack(V[:NORIG])
for k, o in enumerate(ORD):
    if o-2 >= 7:
        mD = (o-1)-len(Lidx(k, o-2))
        if mD > 0:
            G = lemmaD_matrix(k, st_, False); T = [[mpoint(g[i]) for g in G] for i in range(o)]; S = []; cols = list(range(mD))
            for _ in range(mD):
                bi, bc = max(((i, c) for i in range(o) if i not in S for c in cols), key=lambda p: abs(T[p[0]][p[1]]).upper())
                S.append(bi); cols.remove(bc); p = T[bi][bc]
                for i in range(o):
                    if i not in S: f = T[i][bc]/p; T[i] = [mpoint(x-f*y) for x, y in zip(T[i], T[bi])]
            SK[k] = sorted(S)
log('Lemma D, own left-out monomials S_k (stage: monomials): %s; cert2 left out %s' % ({k+1: s for k, s in SK.items()}, CB['drop']))
NEQ = len(system(V))

# ---------------- slice ----------------
if MODE == 'theirs':
    FIX = {IX[n]: s for n, s in CB['fixed'].items()}
else:
    ctx.prec = 512; _, Jr = evaluate([arb(t.mid()) for t in V], list(range(NV))); Jf = tomat(Jr, NV)
    lift = list(range(NORIG, NV)); orig = list(range(NORIG))
    F_ = arb_mat([[Jf[i, j] for j in lift] for i in range(NEQ)]); O_ = arb_mat([[Jf[i, j] for j in orig] for i in range(NEQ)])
    for j in range(NORIG):     # normalize the columns of the original coordinates (before projecting out the fit coefficients)
        nj = sum((O_[i, j]**2 for i in range(NEQ)), ZERO).sqrt()
        if nj > 0:
            for i in range(NEQ): O_[i, j] = arb((O_[i, j]/nj).mid())
    Ft = F_.transpose(); X_ = (Ft*F_).solve(Ft*O_, algorithm='approx').mid(); Cm_ = (O_-F_*X_).mid()
    nrm = [sum((Cm_[i, j]**2 for i in range(NEQ)), ZERO).mid() for j in range(NORIG)]; act = []
    for step in range(NEQ-len(lift)):
        j = max((j for j in range(NORIG) if j not in act), key=lambda j: nrm[j]); act.append(j); pv = arb(nrm[j]).sqrt()
        qv = arb_mat([[arb((Cm_[i, j]/pv).mid()) for i in range(NEQ)]]); s = qv*Cm_; Cm_ = (Cm_-qv.transpose()*s).mid()
        nrm = [arb((nrm[l]-s[0, l]**2).mid()) for l in range(NORIG)]
    rest = max(nrm[j] for j in range(NORIG) if j not in act); rest = abs(rest)
    log('own slice: greedy column pivoting (columns normalized, fit coefficients projected out); last pivot %s, largest remaining column %s' % (fmt(pv), fmt(rest.sqrt())))
    ctx.prec = PREC
    FIX = {j: arb(q(PREV['zero'][NM[j]][0]).mid()).str(60, radius=False) for j in orig if j not in act}
    theirs = set(CB['fixed']); mine = {NM[j] for j in FIX}
    log('own fixed coordinates: %d; %d of them not fixed by cert2: %s' % (len(FIX), len(mine-theirs), sorted(mine-theirs)))
FIXB = {i: q(s) for i, s in FIX.items()}           # exact decimal rationals, enclosed
for i, t in FIXB.items(): V[i] = t
ACT = [i for i in range(NV) if i not in FIX]; assert len(ACT) == NEQ, (len(ACT), NEQ)
log('equations %d = unknowns %d (%d coordinates fixed); left out by Lemma D: %d' % (NEQ, len(ACT), len(FIX), sum(len(s) for s in SK.values())))

# ---------------- Newton (chord iterations with an approximate inverse) ----------------
def approx_inverse(x):
    vals = list(V); [vals.__setitem__(i, t) for i, t in zip(ACT, x)]; ctx.prec = 320
    _, Jr = evaluate([arb(t.mid()) for t in vals], ACT); Jm = tomat(Jr, NEQ).mid(); n = NEQ
    Y = Jm.solve(arb_mat([[int(i == j) for j in range(n)] for i in range(n)]), algorithm='approx').mid(); ctx.prec = PREC; return Y
def Fval(x, extra=None):
    vals = list(V); [vals.__setitem__(i, t) for i, t in zip(ACT, x)]; f = system(vals)
    if extra: f = extra(f)
    return f
x = [arb(V[i].mid()) for i in ACT]; f0 = Fval(x); log('max|F| at the start %s' % fmt(max(mag(t) for t in f0)))
x_start = list(x); Y = approx_inverse(x)
for it in range(14):
    F = arb_mat([[t.mid()] for t in Fval(x)]); st = Y*F; x = [arb((t-st[i, 0]).mid()) for i, t in enumerate(x)]
    sz = max(abs(st[i, 0]).upper() for i in range(NEQ)); log('  chord step %d: max|step| %s' % (it, fmt(sz)))
    if sz < arb('1e-470'): break
log('distance of the zero from the start (active coordinates): %s' % fmt(max(abs(a-b).upper() for a, b in zip(x, x_start))))

# ---------------- Krawczyk ----------------
def krawczyk(x0, rr, extra=None):
    n = NEQ; Y = approx_inverse(x0); R = [arb(rr)*max(ONE, abs(t).upper()) for t in x0]; R = [arb(t.upper()) for t in R]
    vals = list(V); [vals.__setitem__(i, t) for i, t in zip(ACT, x0)]; f0 = system(vals)
    if extra: f0 = extra(f0)
    X = [arb(t.mid(), r) for t, r in zip(x0, R)]; valsX = list(V); [valsX.__setitem__(i, t) for i, t in zip(ACT, X)]
    _, Jr = evaluate(valsX, ACT); JX = tomat(Jr, n); YF = Y*arb_mat([[t] for t in f0]); Mm = arb_mat([[int(i == j) for j in range(n)] for i in range(n)])-Y*JX
    Mabs = arb_mat(n, n); [Mabs.__setitem__((i, j), abs(Mm[i, j]).upper()) for i in range(n) for j in range(n)]
    S = Mabs*arb_mat([[t] for t in R]); K = [abs(YF[i, 0]).upper()+S[i, 0].upper() for i in range(n)]
    ok = all(K[i] < R[i] for i in range(n)); worst = max((K[i]/R[i]).upper() for i in range(n)); nrm = max(sum((Mabs[i, j] for j in range(n)), ZERO).upper() for i in range(n))
    log('Krawczyk n = %d, radius %s max(1,|x|): max |K - x0|/r %s, row-sum norm of 1 - Y J(X) %s: %s' % (n, rr, fmt(worst), fmt(nrm), 'PASSED' if ok else 'FAILED'))
    if not ok: raise ArithmeticError('Krawczyk test failed')
    return [arb(t.mid(), k) for t, k in zip(x0, K)]
if CONTROLS:
    eps = arb('1e-40')
    def attempt(name, f):
        try: f(); log('CONTROL %s: PASSED' % name)
        except (ArithmeticError, ZeroDivisionError) as err: log('CONTROL %s: rejected (%s)' % (name, err))
    attempt('unchanged', lambda: krawczyk(x, RBOX))
    g = random.Random(29)
    for i in sorted(g.sample(range(NEQ), 4))+[NEQ-1]:
        attempt('1e-40 added to equation %d' % (i+1), lambda: krawczyk(x, RBOX, lambda f: [t+eps if k == i else t for k, t in enumerate(f)]))
    for i in sorted(g.sample(range(NEQ), 3)):
        attempt('center coordinate %s + 1e-40' % NM[ACT[i]], lambda: krawczyk(x[:i]+[x[i]+eps]+x[i+1:], RBOX))
    keep = list(RAT)
    for i in range(len(RAT)):
        RAT[i] = keep[i]+eps; attempt('mark ratio %d + 1e-40' % (i+1), lambda: krawczyk(x, RBOX)); RAT[i] = keep[i]
    sys.exit()
for rr in RBOX.split(','): ZB = krawczyk(x, rr)
Z = list(V); [Z.__setitem__(i, t) for i, t in zip(ACT, ZB)]
log('enclosure of the zero: largest radius %s (active), fixed coordinates exact decimals as balls' % fmt(max(t.rad() for t in ZB)))
d, a, xs, st = unpack(Z[:NORIG])

# ---------------- comparison with cert2's box ----------------
cmp_ok = True; dist = ZERO
for n, (m_, r_) in zip(CB['names'], CB['box']):
    their = q(m_)+arb(0, q(r_)); mine = Z[IX[n]]
    if not mine.overlaps(their): cmp_ok = False
    dist = max(dist, abs(arb(mine.mid())-arb(their.mid())).upper())
log("comparison with cert2's box (%s): all %d coordinates overlap: %s; largest distance of the midpoints %s" % (CBOX.split('/')[-1], len(CB['names']), cmp_ok, fmt(dist)))

# ---------------- Lemma D on the box ----------------
for k in sorted(SK):
    G = lemmaD_matrix(k, st, True); C = arb_mat([[g[i] for g in G] for i in SK[k]]); dt = C.det()
    assert not has0(dt), 'Lemma D minor not regular'
    # consistency: the left-out residuals contain 0
    y, f = st[k]; L = [functional(it, st) for it in LST[k]]; wS = [Z[IX['wS%d[%d]' % (k+1, l)]] for l in range(len(L))]
    res = [f[i+1]-y*f[i]-sum((wS[l]*L[l][i] for l in range(len(L))), ZERO) for i in SK[k]]
    # J g in U(o-1): every functional of L(o-1) kills J g (consistency)
    inc = [sum((Lf[i]*g[i] for i in range(len(g))), ZERO) for g in G for Lf in L]
    log('Lemma D at new stage %d (order %d): monomials %s, minor det %s (regular); left-out residuals contain 0: %s (<= %s); L(o-1) on J U(o-2) contains 0: %s (<= %s)' % (k+1, ORD[k], SK[k], dt.str(6), all(has0(t) for t in res), fmt(max(mag(t) for t in res)), all(has0(t) for t in inc), fmt(max(mag(t) for t in inc))))

# ---------------- the linear system of the second part (Lemma A), on the box ----------------
A = [list(r) for r in oA]; c = list(oc); z = list(oz); ROWS = []      # ROWS: (name, order, functional, row)
for o, f, r in orow: ROWS.append(('opening order %d' % o, min(o, e+1), f, r))
def lincomb(ws, rows):
    n = len(c); out = [ZERO]*n
    for w, r in zip(ws, rows):
        for i, t in enumerate(r): out[i] = out[i]+w*t
    return out
mindist = [None]
def add_stage(y, f0, g, p):
    n = len(c); m = []
    for i in range(n):
        if p[i].is_zero(): m.append(ZERO); continue
        dd = y-c[i]
        if has0(dd): raise ZeroDivisionError('node equal to an earlier node')
        md = abs(dd).lower(); mindist[0] = md if mindist[0] is None or md < mindist[0] else mindist[0]; m.append(p[i]/dd)
    A.append([g[j]+sum((m[i]*A[i][j] for i in range(j+1, n)), ZERO) for j in range(n)]); z.append(f0+sum((mi*zi for mi, zi in zip(m, z)), ZERO)); c.append(y)
    return [-t for t in m]+[ONE]
newrow = {}
def rowof(item): kind, r = item; return r[2] if kind == 'o' else newrow[r]
for k, o in enumerate(ORD):
    y, f = st[k]; L = LST[k]; m = len(L)
    g = lincomb([Z[IX['wJ%d[%d]' % (k+1, l)]] for l in range(m)], [rowof(it) for it in L])
    p = lincomb([Z[IX['wS%d[%d]' % (k+1, l)]] for l in range(m)], [rowof(it) for it in L])
    newrow[k] = add_stage(y, f[0], g, p); ROWS.append(('new stage %d' % (k+1), o, f, newrow[k]))
ps = psis(d, a, xs); LEr = [rowof(it) for it in LE]; LEf = [functional(it, st) for it in LE]; mE = len(LE)
rho = lincomb([Z[IX['c0[%d]' % l]] for l in range(mE)], LEr); ROWS.append(('rho_0', e, ps[0], rho)); chain = []
for i in range(1, I_+1):
    use_r = LEr+chain; use_f = LEf+[ps[j] for j in range(1, i)]
    if ('c%d[0]' % i) in IX or i == 1:
        w = [Z[IX['c%d[%d]' % (i, l)]] for l in range(len(use_r))]
    else:   # no equations: the e+1 functionals must span P_e^*; certified square solve
        assert len(use_f) == e+1
        Msq = arb_mat([[t[m_] for t in use_f] for m_ in range(e+1)]); W = Msq.solve(arb_mat([[ps[i][m_+1]*q(Fr(1, m_+1))] for m_ in range(e+1)]))
        w = [W[l, 0] for l in range(e+1)]; log('chain stage %d: integration predecessor from a certified %d x %d solve (front)' % (i, e+1, e+1))
    g = lincomb(w, use_r); new = add_stage(xs[i-1], ps[i][0], g, rho); chain.append(new); rho = new; ROWS.append(('rho_%d' % i, e+1, ps[i], new))
n2 = len(c); log('linear system: %d stages; smallest |new node - earlier node| (unit s) %s' % (n2, fmt(mindist[0])))
# front: e+1 rows of order >= e with independent functionals on P_e
Fm = arb_mat([[t[m_] for t in LEf+[ps[j] for j in range(1, I_)]] for m_ in range(e+1)]); dF = Fm.det(); assert not has0(dF)
log('front: %d rows of order >= %d (the %d of L(%d) and rho_1..rho_%d), functionals independent on P_%d: det %s' % (e+1, e, mE, e, I_-1, e, dF.str(5)))
# (H1), (H2): rho C^i
for i in range(I_+1):
    ROWS.append(('rho C^%d' % i, e+1 if i <= I_-1 else e, ps[I_][i:], [t*cc**i for t, cc in zip(rho, c)]))
# (H3)
marks = [ZERO, a]+[a*t for t in RAT]; X2 = [1-d*t for t in c]
assert all(not has0(t) for t in rho); assert all(not has0(t-m_) for t in X2 for m_ in marks); assert all(not has0(marks[i]-marks[j]) for i in range(NG) for j in range(i))
log('(H3): all %d entries of rho nonzero (smallest %s); 1 - d c_s differs from every mark (smallest %s); marks distinct (smallest %s)' % (n2, fmt(min(abs(t).lower() for t in rho)), fmt(min(abs(t-m_).lower() for t in X2 for m_ in marks)), fmt(min(abs(marks[i]-marks[j]).lower() for i in range(NG) for j in range(i)))))
# all words of length <= e+1 applied to z, for every row, in ball arithmetic
Am = arb_mat(n2, n2); [Am.__setitem__((i, j), A[i][j]) for i in range(n2) for j in range(i)]
Cm = arb_mat(n2, n2); [Cm.__setitem__((i, i), c[i]) for i in range(n2)]
Vl = arb_mat([[t] for t in z]); co = [Fr(1)]; worst = ZERO; bad = []; ctrl = {}
Rm = arb_mat([[r[i] if i < len(r) else ZERO for i in range(n2)] for _, _, _, r in ROWS])
for l in range(e+2):
    P = Rm*Vl
    for ri, (name, o, nu, r) in enumerate(ROWS):
        if l <= o:
            for wi in range(Vl.ncols()):
                dlt = P[ri, wi]-q(co[wi])*nu[l]
                if not has0(dlt): bad.append((name, l, wi))
                worst = max(worst, abs(dlt).upper())
        elif l == o+1 and name.startswith('rho C'):
            ctrl[name] = max(abs(P[ri, wi]-q(co[wi])*nu[l]).lower() for wi in range(Vl.ncols()))
    if l <= e:
        AV, CV = Am*Vl, Cm*Vl; nc = Vl.ncols(); Vn = arb_mat(n2, 2*nc)
        for i in range(n2):
            for j in range(nc): Vn[i, j] = AV[i, j]; Vn[i, nc+j] = CV[i, j]
        Vl = Vn; co = [t/(l+1) for t in co]+co
log('words: all %d words of length <= %d applied to z; rows tested: %d (opening rows, %d new stages, rho_0..rho_%d, rho C^i for i = 0..%d)' % (2**(e+2)-1, e+1, len(ROWS), NST, I_, I_))
log('   every defect r w(A,C) z - nu(w(J,s)1) with |w| <= order contains 0: %s (failures %d: %s); largest %s' % (not bad, len(bad), bad[:5], fmt(worst)))
log('   control: rho C^%d on words of length %d (one more than (H1) needs): largest certified lower bound of |defect| %s' % (I_, e+1, fmt(ctrl['rho C^%d' % I_])))
json.dump({'mode': MODE, 'names': NM, 'fixed': {NM[i]: s for i, s in FIX.items()}, 'S': {str(k+1): s for k, s in SK.items()},
           'zero': {n: [t.mid().str(700, radius=False), fmt(t.rad()+abs(arb(t.mid().str(700, radius=False))-t.mid()).upper(), 5)] for n, t in zip(NM, Z)}},
          open(OUT, 'w'))
log('written', OUT)
