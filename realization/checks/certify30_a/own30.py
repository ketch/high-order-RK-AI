"""Checker A of realization/certify30: own formulation and own interval test of the second part `u30P_1` (order 30, 100 stages).
Own code: python-flint (arb, arb_mat) only; nothing from ballc.py, cert2.py or opening.py.

Formulation ("lifted"; no kernels, no fit minors): the fit coefficients are unknowns.
  For new stage k (order o, node y, moments f[0..o]) with list L_k = (own independent subset of the opening functionals of order >= o-1)
  + (functionals of the earlier new stages of order >= o-1):
    EJ[k,i]: f[i+1]/(i+1) - sum_l wJ_l L_l[i] = 0,         i = 0..o-1     (f J = sum wJ L on P_(o-1): (A_J), with the predecessor row)
    ES[k,i]: f[i+1] - y f[i] - sum_l wS_l L_l[i] = 0,       i = 0..o-1     (f((s-y).) = sum wS L on P_(o-1): (A_s))
    minus the equations ES[k,i], i in S_k (Lemma D, o-2 >= 7), |S_k| = dim U(o-2), where the square matrix
    [functionals of L(o-2) on P_(o-2) ; unit functionals g -> g_(i-1), i in S_k] is regular (certified on the box).
  Chain (Theorem E with I > 0): psi_I(p) = int_0^1 prod_marks (1-t-m) p(t/d) dt, psi_(i-1) = psi_i((s-x_i).);
    C0: psi_0 = sum c0 Lc on P_e;  C1: psi_1 J = sum c1 Lc on P_e;  Ci (i >= 2): psi_i J = sum ci (Lc + psi_1..psi_(i-1)) on P_e,
    as long as the list has fewer than e+1 elements; Lc = own opening list of order e + new stages of order >= e.
Unknowns: d, a, x_1..x_I, y_k and f_k[0..o_k] (normalized as in cert2: stored functional / |largest moment|), all fit coefficients.
Slice: the fixed coordinates and their exact decimal values of cert2's box.json ("theirs"), or the same coordinates with the values
rounded to 60 digits ("round60"). Marks: the balls of pred28_exact.json. Then chord Newton, Krawczyk's test (marks and fixed values
as balls), and on the certified box: Lemma D minors (own and cert2's choices), chain closure, the linear system by Lemma A
(every division certified), (H3), and all words through length e+1 for all new rows, chain rows and rho C^i [I, consistency].

usage: python3 own30.py SECOND.json OPENING.json MARKS.json BOX.json SLICE DROP RADII [controls]
   SLICE: theirs | round60   DROP: own | cert2   RADII: e.g. 1e-150,1e-200   (env BITS, default 1100)"""
import sys, os, json, time
from fractions import Fraction as Fr
from decimal import Decimal, Context
from flint import arb, arb_mat, ctx, fmpq
T0 = time.time()
def log(*a): print('[%5.0f s]' % (time.time()-T0), *a, flush=True)
BITS = int(os.environ.get('BITS', '1100')); ctx.prec = BITS
D = json.load(open(sys.argv[1])); O = json.load(open(sys.argv[2])); MK = json.load(open(sys.argv[3])); BX = json.load(open(sys.argv[4]))
SLICE, DROPMODE = sys.argv[5], sys.argv[6]; RADII = sys.argv[7].split(','); CONTROLS = sys.argv[8:] == ['controls']
e, I_, KD = D['e'], D['I'], D['K']; n0 = KD+1; ORD = [s[0] for s in D['stages']]; NST = len(ORD); NG = n0+1-I_
log('BITS %d; second part: %d new stages, orders %s; e = %d, I = %d, n = K+1 = %d, g = %d marks; p = n+e+2 = %d' % (BITS, NST, ORD, e, I_, n0, NG, n0+e+2))
assert D['op'] == 5 and len(D['x']) == I_ and NG == 7 and e <= n0
ZERO = arb(0)
def frac(s): f = Fr(s); return arb(f.numerator)/arb(f.denominator)     # ball containing the rational
def dec(s): return arb(s)                                                 # ball containing the decimal (arb_set_str)
def mag(x): return abs(x).upper()
def fmt(x): return arb(x).str(3, radius=False)
# ---------------------------------------------------------------- k and the opening
Q5 = [48, -346, 72, 723, -738, 216]
def peval(c, x): r = ZERO*0; [r := r*x+cc for cc in reversed(c)]; return r
def kroot():
    x = arb('0.1493')
    for _ in range(40): x = (x-peval(Q5, x)/peval([i*c for i, c in enumerate(Q5)][1:], x)).mid()
    man, ex = x.mid().man_exp(); m = fmpq(int(man))*(fmpq(2)**int(ex) if int(ex) >= 0 else fmpq(1, 2**(-int(ex))))
    eps = fmpq(1, 2**(BITS-30)); lo, hi = m-eps, m+eps
    pq = lambda q: sum((fmpq(c)*q**i for i, c in enumerate(Q5)), fmpq(0))
    assert pq(lo)*pq(hi) < 0, 'no sign change'
    dp = peval([i*c for i, c in enumerate(Q5)][1:], arb('0.1495', '0.0005')); assert not dp.contains(0), "p' may vanish on [0.149, 0.150]"
    assert fmpq(149, 1000) < lo and hi < fmpq(150, 1000)
    return arb(m)+arb(fmpq(2))*arb(eps)*arb(0, 1)
k = kroot(); log('k: root of the quintic in [0.149, 0.150] (sign change on an interval of width 2^-%d; p\' != 0 on [0.149, 0.150], so unique): %s' % (BITS-31, k.str(25)))
def qk(l): r = ZERO; [r := r*k+frac(c) for c in reversed(l)]; return r
DISC = qk(O['disc'][0]); assert DISC > 0; RT = DISC.sqrt()
def cv(t): return qk(t[0])+RT*qk(t[1])
oA = [[cv(t) for t in r][:i] for i, r in enumerate(O['A'])]; oc = [cv(t) for t in O['c']]; oz = [cv(t) for t in O['z']]
orow = [(o, [cv(t) for t in f], [cv(t) for t in r]) for o, f, r in O['rows']]
NOP = len(oc); assert NOP == 15 and orow[0][0] == 99
# ---------------------------------------------------------------- own opening lists (independent subsets, chosen by own greedy rule)
def mids(M): return [[x.mid() for x in r] for r in M]
def greedy(fs, j):
    """indices of a maximal independent subset of the functionals fs on P_j, scanning fs in the given order (rank decided at midpoints)"""
    basis = []; keep = []
    for idx, f in enumerate(fs):
        v = [f[i].mid() for i in range(j+1)]
        for b in basis:
            c = sum((v[i]*b[i] for i in range(j+1)), ZERO)/sum((b[i]*b[i] for i in range(j+1)), ZERO); v = [(v[i]-c*b[i]).mid() for i in range(j+1)]
        nv = max(mag(t) for t in v); nf = max(mag(t) for t in f[:j+1])
        if nv > nf*arb('1e-40'): basis.append(v); keep.append(idx)
    return keep
EXACT_RANK = {7: 6, 8: 4, 9: 2}          # exact_open_own.py [X]
BASE = {}
for j in range(7, e+3):
    cand = sorted([r for r in orow if r[0] >= j], key=lambda r: -r[0])          # own order: E_0, the order-9 row, order 8, order 7
    keep = greedy([r[1] for r in cand], j); BASE[j] = [cand[i] for i in keep]
    assert len(BASE[j]) == EXACT_RANK.get(j, 1), (j, len(BASE[j]))
log('own opening lists (orders of the rows kept): %s' % {j: [r[0] for r in BASE[j]] for j in range(7, 11)})
# ---------------------------------------------------------------- coordinates
NM = ['d', 'a']+['x%d' % (i+1) for i in range(I_)]; IX = {}
iy, iff = [], []
for kk, o in enumerate(ORD):
    iy.append(len(NM)); NM.append('y%d' % (kk+1)); iff.append(list(range(len(NM), len(NM)+o+1))); NM += ['f%d[%d]' % (kk+1, i) for i in range(o+1)]
NBASE = len(NM); assert NBASE == 425, NBASE
# lists: items ('o', row) opening, ('n', l) new stage, ('p', i) psi_i
def Lst(kk, j): return [('o', r) for r in BASE[j]]+[('n', l) for l in range(kk) if ORD[l] >= j]
LK = [Lst(kk, o-1) for kk, o in enumerate(ORD)]; LK2 = [Lst(kk, o-2) if o-2 >= 7 else None for kk, o in enumerate(ORD)]; LC = Lst(NST, e)
iwJ, iwS = [], []
for kk in range(NST):
    iwJ.append(list(range(len(NM), len(NM)+len(LK[kk])))); NM += ['wJ%d_%d' % (kk+1, l) for l in range(len(LK[kk]))]
    iwS.append(list(range(len(NM), len(NM)+len(LK[kk])))); NM += ['wS%d_%d' % (kk+1, l) for l in range(len(LK[kk]))]
CHL = [LC, LC]; ic = []
for i in range(2, I_+1):
    if len(LC)+i-1 >= e+1: break
    CHL.append(LC+[('p', q) for q in range(1, i)])
NCH = len(CHL)
for i in range(NCH): ic.append(list(range(len(NM), len(NM)+len(CHL[i])))); NM += ['c%d_%d' % (i, l) for l in range(len(CHL[i]))]
NV = len(NM); IDX = {n: i for i, n in enumerate(NM)}
log('chain: equations for chain 0..%d (list sizes %s); the lists reach e+1 = %d functionals with psi_1..psi_%d, so chain stages %d..%d have no equation'
    % (NCH-1, [len(t) for t in CHL], e+1, NCH-1, NCH, I_))
assert len(LC)+(NCH-1) == e+1, 'the chain lists must close at e+1'
# ---------------------------------------------------------------- dual numbers for psi (variables d, a, x_1..x_I = indices 0..I+1)
class Du:
    __slots__ = ('v', 'g')
    def __init__(s, v, g=None): s.v = v; s.g = g or {}
    def __add__(s, o):
        if not isinstance(o, Du): return Du(s.v+o, dict(s.g))
        g = dict(s.g)
        for i, t in o.g.items(): g[i] = g[i]+t if i in g else t
        return Du(s.v+o.v, g)
    __radd__ = __add__
    def __neg__(s): return Du(-s.v, {i: -t for i, t in s.g.items()})
    def __sub__(s, o): return s+(-o)
    def __rsub__(s, o): return (-s)+o
    def __mul__(s, o):
        if not isinstance(o, Du): return Du(s.v*o, {i: t*o for i, t in s.g.items()})
        g = {i: t*o.v for i, t in s.g.items()}
        for i, t in o.g.items(): g[i] = g[i]+t*s.v if i in g else t*s.v
        return Du(s.v*o.v, g)
    __rmul__ = __mul__
NPS = e+I_+4
def psis(V, RAT):
    d = Du(V[0], {0: arb(1)}); a = Du(V[1], {1: arb(1)}); dinv = Du(1/V[0], {0: -1/(V[0]*V[0])})
    marks = [Du(ZERO), a]+[a*r for r in RAT]; W = [Du(arb(1))]
    for m in marks:                                  # multiply by (1 - m) - t
        c0 = 1-m; W = [(W[i]*c0 if i < len(W) else Du(ZERO))+(-W[i-1] if i >= 1 else Du(ZERO)) for i in range(len(W)+1)]
    ps = []; pw = Du(arb(1))
    for i in range(NPS):
        s = Du(ZERO)
        for j, w in enumerate(W): s = s+w*(arb(1)/(i+j+1))
        ps.append(s*pw); pw = pw*dinv
    out = [ps]
    for q in range(I_, 0, -1):
        x = Du(V[1+q], {1+q: arb(1)}); f = out[0]; out.insert(0, [f[i+1]-x*f[i] for i in range(len(f)-1)])
    return out                                       # out[i] = psi_i, i = 0..I
def mom(item, i, V, PS):
    t, x = item
    if t == 'o': return x[1][i], {}
    if t == 'n': return V[iff[x][i]], {iff[x][i]: arb(1)}
    q = PS[x][i]; return q.v, q.g
# ---------------------------------------------------------------- Lemma D drop sets
def regular_minor_cols(M, ncols):
    """columns of a regular square minor of M (rows x ncols), complete pivoting at midpoints"""
    T = mids(M); rows = list(range(len(T))); cols = list(range(ncols)); chosen = []
    for _ in range(len(T)):
        bi, bj, bv = None, None, None
        for i in rows:
            for j in cols:
                v = mag(T[i][j])
                if bv is None or v > bv: bi, bj, bv = i, j, v
        chosen.append(bj); rows.remove(bi); cols.remove(bj); p = T[bi][bj]
        for i in rows: c = T[i][bj]/p; T[i] = [(T[i][q]-c*T[bi][q]).mid() for q in range(ncols)]
    return sorted(chosen)
def lemmaD_matrix(kk, V, PS, S):
    o = ORD[kk]; L2 = LK2[kk]; keep = [c for c in range(o-1) if c+1 not in S]
    return [[mom(it, c, V, PS)[0] for c in keep] for it in L2]
# ---------------------------------------------------------------- start point
def normf(f): f = [frac(t) for t in f]; m = abs(max(f, key=lambda t: float(mag(t).str(15, radius=False)))).mid(); return [(t/m).mid() for t in f]
V0 = [None]*NV; V0[0] = frac(D['d']).mid(); V0[1] = frac(D['marks'][0]).mid()
for i in range(I_): V0[2+i] = frac(D['x'][i]).mid()
for kk, (o, y, f) in enumerate(D['stages']):
    V0[iy[kk]] = frac(y).mid(); fn = normf(f)
    for i in range(o+1): V0[iff[kk][i]] = fn[i]
RATB = [dec(m)+arb(r)*arb('1.001')*arb(0, 1) for m, r in MK['ratios']]; RATM = [t.mid() for t in RATB]
assert all(t.rad() < arb('1e-300') for t in RATB) or BITS < 1000
log('mark ratios (pred28_exact.json): radius <= %s at %d bits; stored marks of u30P_1 / a minus the ratios: %s'
    % (fmt(max(t.rad() for t in RATB)), BITS, fmt(max(mag(frac(D['marks'][1+i])/frac(D['marks'][0])-RATM[i]) for i in range(5)))))
PS0 = psis(V0, RATM)
DROP = {}
for kk, o in enumerate(ORD):
    if LK2[kk] is None: continue
    L2 = LK2[kk]; mdim = (o-1)-len(L2)
    if mdim <= 0: continue          # no equation left out (keeping all equations is always sufficient)
    if DROPMODE == 'cert2': DROP[kk] = sorted(BX['drop'][str(kk+1)])
    else:
        M = [[mom(it, c, V0, PS0)[0] for c in range(o-1)] for it in L2]; keep = regular_minor_cols(M, o-1); DROP[kk] = sorted(c+1 for c in range(o-1) if c not in keep)
    assert len(DROP[kk]) == mdim and all(1 <= i <= o-1 for i in DROP[kk])
assert DROPMODE != 'cert2' or sorted(int(t)-1 for t in BX['drop']) == sorted(DROP)
log('Lemma D drop sets (%s; new stage: monomials s^i whose multiplication equations are left out): %s; cert2: %s' % (DROPMODE, {kk+1: v for kk, v in DROP.items()}, BX['drop']))
# ---------------------------------------------------------------- the system
def system(V, RAT, jac=False, eqadd=None):
    PS = psis(V, RAT); F = []; JJ = []
    def put(val, g):
        F.append(val)
        if jac: JJ.append(g)
    for kk, o in enumerate(ORD):
        y = V[iy[kk]]; f = [V[q] for q in iff[kk]]; L = LK[kk]; drop = DROP.get(kk, [])
        for i in range(o):
            ms = [mom(it, i, V, PS) for it in L]
            # EJ
            val = f[i+1]/(i+1)-sum((V[w]*m for w, (m, _) in zip(iwJ[kk], ms)), ZERO); g = {}
            if jac:
                g[iff[kk][i+1]] = arb(1)/(i+1)
                for w, (m, dm) in zip(iwJ[kk], ms):
                    g[w] = -m
                    for v, t in dm.items(): g[v] = g.get(v, ZERO)-V[w]*t
            put(val, g)
            if i in drop: continue
            val = f[i+1]-y*f[i]-sum((V[w]*m for w, (m, _) in zip(iwS[kk], ms)), ZERO); g = {}
            if jac:
                g[iff[kk][i+1]] = arb(1); g[iff[kk][i]] = g.get(iff[kk][i], ZERO)-y; g[iy[kk]] = -f[i]
                for w, (m, dm) in zip(iwS[kk], ms):
                    g[w] = g.get(w, ZERO)-m
                    for v, t in dm.items(): g[v] = g.get(v, ZERO)-V[w]*t
            put(val, g)
    for ci in range(NCH):
        L = CHL[ci]
        for i in range(e+1):
            tgt = PS[0][i] if ci == 0 else PS[ci][i+1]*(arb(1)/(i+1))
            ms = [mom(it, i, V, PS) for it in L]
            val = tgt.v-sum((V[w]*m for w, (m, _) in zip(ic[ci], ms)), ZERO); g = {}
            if jac:
                g = dict(tgt.g)
                for w, (m, dm) in zip(ic[ci], ms):
                    g[w] = g.get(w, ZERO)-m
                    for v, t in dm.items(): g[v] = g.get(v, ZERO)-V[w]*t
            put(val, g)
    if eqadd is not None: F[eqadd[0]] = F[eqadd[0]]+eqadd[1]
    return F, JJ
for i in range(NBASE, NV): V0[i] = ZERO
NEQ = len(system(V0, RATM)[0])
# fit coefficients at the start: least squares (normal equations) at the stored point
def lsq(M, t):
    A = arb_mat(len(M), len(M[0]), [x.mid() for r in M for x in r]); b = arb_mat(len(t), 1, [x.mid() for x in t]); At = A.transpose()
    return [x.mid() for x in (At*A).solve(At*b).entries()]
for kk, o in enumerate(ORD):
    y = V0[iy[kk]]; f = [V0[q] for q in iff[kk]]; M = [[mom(it, i, V0, PS0)[0] for it in LK[kk]] for i in range(o)]
    for w, v in zip(iwJ[kk], lsq(M, [f[i+1]/(i+1) for i in range(o)])): V0[w] = v
    for w, v in zip(iwS[kk], lsq(M, [f[i+1]-y*f[i] for i in range(o)])): V0[w] = v
for ci in range(NCH):
    M = [[mom(it, i, V0, PS0)[0] for it in CHL[ci]] for i in range(e+1)]
    t = [PS0[0][i].v for i in range(e+1)] if ci == 0 else [PS0[ci][i+1].v/(i+1) for i in range(e+1)]
    for w, v in zip(ic[ci], lsq(M, t)): V0[w] = v
F0 = system(V0, RATM)[0]
log('equations %d; unknowns %d (425 coordinates of cert2 + %d fit coefficients); max|F| at the stored zero with least-squares fit coefficients: %s'
    % (NEQ, NV, NV-NBASE, fmt(max(mag(t) for t in F0))))
# ---------------------------------------------------------------- slice
FIXN = list(BX['fixed'].keys()); assert all(IDX[n] < NBASE for n in FIXN)
fixval = {}
for n, s in BX['fixed'].items():
    if SLICE == 'round60': s = str(Context(prec=60).create_decimal(s))
    fixval[IDX[n]] = (s, dec(s))
diff = max(mag(V0[i]-v) for i, (s, v) in fixval.items())
log('slice %s: %d fixed coordinates (those of cert2\'s box.json); largest |fixed value - normalized stored value| %s' % (SLICE, len(FIXN), fmt(diff)))
for i, (s, v) in fixval.items(): V0[i] = v                 # balls containing the exact decimal values
ACT = [i for i in range(NV) if i not in fixval]; NA = len(ACT)
assert NA == NEQ, (NA, NEQ)
def full(w): V = list(V0); [V.__setitem__(i, t) for i, t in zip(ACT, w)]; return V
def Fv(w, RAT, eqadd=None): return system(full(w), RAT, False, eqadd)[0]
def Jm(w, RAT):
    _, JJ = system(full(w), RAT, True); pos = {v: c for c, v in enumerate(ACT)}; ent = [ZERO]*(NEQ*NA)
    for r, g in enumerate(JJ):
        for v, t in g.items():
            if v in pos: ent[r*NA+pos[v]] = t
    return arb_mat(NEQ, NA, ent)
# Jacobian test against central differences [N, test of the program]
w0 = [V0[i] for i in ACT]
import random
rg = random.Random(7); J0 = Jm(w0, RATM); h = arb('1e-120'); worst = ZERO
for _ in range(3):
    dv = [arb(rg.randint(-1000, 1000))/1000 for _ in range(NA)]
    fp = Fv([a+h*b for a, b in zip(w0, dv)], RATM); fm = Fv([a-h*b for a, b in zip(w0, dv)], RATM)
    Jd = J0*arb_mat(NA, 1, dv); worst = max(worst, max(mag((p-q)/(2*h)-Jd[r, 0]) for r, (p, q) in enumerate(zip(fp, fm))))
log('Jacobian vs central differences (step 1e-120, 3 random directions): largest difference %s' % fmt(worst))
# ---------------------------------------------------------------- chord Newton
t1 = time.time(); Y = J0.mid().inv().mid(); log('Y = inverse of the midpoint Jacobian at the start (%.0f s)' % (time.time()-t1))
w = [x.mid() for x in w0]
for it in range(8):
    f = Fv(w, RATM); st = Y*arb_mat(NA, 1, [x.mid() for x in f]); w = [(a-st[i, 0]).mid() for i, a in enumerate(w)]
    log('   chord Newton: max|F| %s, max|step| %s' % (fmt(max(mag(t) for t in f)), fmt(max(mag(st[i, 0]) for i in range(NA)))))
dist = max(mag(a-b)/max(arb(1), mag(b)) for a, b, i in zip(w, w0, ACT) if i < NBASE)
log('distance of the zero from the stored zero (425 coordinates, relative to max(1,|x|)): %s' % fmt(dist))
# ---------------------------------------------------------------- Krawczyk
def krawczyk(w, rr, RAT, eqadd=None, quiet=False):
    rr = arb(rr); r = [(rr*max(arb(1), mag(x))).mid() for x in w]; X = [x+ri*arb(0, 1) for x, ri in zip(w, r)]
    rX = [arb(x.rad()) for x in X]; assert all(x.mid() == y for x, y in zip(X, w)) and all(not (a < b) for a, b in zip(rX, r))   # X_j = x0_j +- rX_j, rX_j >= r_j
    f0 = arb_mat(NA, 1, Fv(w, RAT, eqadd)); yf = Y*f0; JX = Jm(X, RAT); M = Y*JX
    ok = True; worst_ratio = 0.0; worst_norm = 0.0; K = []
    for i in range(NA):
        s = mag(yf[i, 0]); t = ZERO
        for j in range(NA):
            m = M[i, j]
            if i == j: m = 1-m
            if m.is_zero(): continue
            t = t+mag(m)*rX[j]
        K.append(-yf[i, 0]+t*arb(0, 1)); ok = ok and ((s+t) < r[i])
        worst_ratio = max(worst_ratio, float(((s+t)/r[i]).upper().str(5, radius=False))); worst_norm = max(worst_norm, float((t/r[i]).upper().str(5, radius=False)))
    if not quiet: log('   Krawczyk n = %d, radius r = %s * max(1,|x|): max_i |K_i - x0_i| / r_i <= %.3g, max_i (|1 - Y J(X)| r)_i / r_i <= %.3g : %s' % (NA, rr.str(3, radius=False), worst_ratio, worst_norm, 'PASSED' if ok else 'FAILED'))
    return ok, [x+k for x, k in zip(w, K)], worst_ratio
assert all(x.is_exact() for x in w)
if CONTROLS:
    ok, _, q = krawczyk(w, RADII[0], RATB); log('CONTROL unchanged: %s (%.3g)' % ('passed' if ok else 'rejected', q))
    eps = arb('1e-40'); rg = random.Random(5)
    for j in sorted(rg.sample(range(NEQ), 5))+[NEQ-1]:
        ok, _, q = krawczyk(w, RADII[0], RATB, (j, eps), True); log('CONTROL 1e-40 added to equation %d of %d: %s (max |K-x0|/r = %.3g)' % (j+1, NEQ, 'passed' if ok else 'rejected', q))
    for i in range(5):
        R2 = list(RATB); R2[i] = R2[i]+eps; ok, _, q = krawczyk(w, RADII[0], R2, None, True); log('CONTROL mark ratio %d + 1e-40: %s (%.3g)' % (i+1, 'passed' if ok else 'rejected', q))
    for i in sorted(rg.sample(range(NA), 3)):
        w2 = list(w); w2[i] = w2[i]+eps; ok, _, q = krawczyk(w2, RADII[0], RATB, None, True); log('CONTROL center %s + 1e-40: %s (%.3g)' % (NM[ACT[i]], 'passed' if ok else 'rejected', q))
    sys.exit()
for rr in RADII:
    ok, Z, _ = krawczyk(w, rr, RATB)
    if not ok: raise ArithmeticError('Krawczyk test failed')
V = full(Z); RAT = RATB
log('certified: a unique zero in the box, for every value of the marks and of the fixed coordinates in their balls; enclosure radius <= %s' % fmt(max(x.rad() for x in Z)))
# compare with cert2's box
cb = [dec(m)+arb(r)*arb(0, 1) for m, r in BX['box']]; assert BX['names'] == NM[:NBASE]
ov = all(V[i].overlaps(cb[i]) for i in range(NBASE)); md = max(mag(V[i].mid()-cb[i].mid()) for i in range(NBASE))
log('cert2 box.json: all 425 coordinates overlap with this enclosure: %s; largest midpoint distance %s; largest radius here %s, there %s'
    % (ov, fmt(md), fmt(max(V[i].rad() for i in range(NBASE))), fmt(max(cb[i].rad() for i in range(NBASE)))))
PS = psis(V, RAT)
# ---------------------------------------------------------------- Lemma D minors, lists, chain closure
for kk in sorted(DROP):
    o = ORD[kk]
    for name, S in (('own' if DROPMODE == 'own' else 'cert2', DROP[kk]), ('cert2', BX['drop'][str(kk+1)])):
        dt = arb_mat(lemmaD_matrix(kk, V, PS, S)).det(); assert not dt.contains(0), (kk, S)
    S2 = BX['drop'][str(kk+1)]; d1 = arb_mat(lemmaD_matrix(kk, V, PS, DROP[kk])).det(); d2 = arb_mat(lemmaD_matrix(kk, V, PS, S2)).det()
    log('   Lemma D, new stage %d (order %d, dim U(%d) = %d): [L(%d) ; unit rows] regular for S = %s (det %s) and for cert2\'s S = %s (det %s)'
        % (kk+1, o, o-2, len(S2), o-2, DROP[kk], d1.str(5), S2, d2.str(5)))
def regdet(fs, j):
    cols = regular_minor_cols(fs, j+1); return arb_mat([[f[c] for c in cols] for f in fs]).det()
for j in range(7, 10):
    dt = regdet([r[1] for r in BASE[j]], j); assert not dt.contains(0)
log('   own opening lists of orders 7, 8, 9: regular minors (sizes %d, %d, %d = exact ranks), so their spans are those of all opening rows of these orders' % tuple(len(BASE[j]) for j in (7, 8, 9)))
for kk, o in enumerate(ORD):
    dt = regdet([[mom(it, i, V, PS)[0] for i in range(o)] for it in LK[kk]], o-1); assert not dt.contains(0)
log('   every list L_k is independent on P_(o-1) (certified regular minor)')
CL = [[mom(it, i, V, PS)[0] for i in range(e+1)] for it in LC]+[[PS[q][i].v for i in range(e+1)] for q in range(1, NCH)]
assert len(CL) == e+1; dCL = arb_mat(CL).det(); assert not dCL.contains(0)
log('   chain closure / front e: the %d functionals (%d of L(%d), psi_1..psi_%d) form a regular %dx%d matrix on P_%d (det %s): they span P_%d^*, so psi_i J (i = %d..%d) needs no equation'
    % (e+1, len(LC), e, NCH-1, e+1, e+1, e, dCL.str(5), e, NCH, I_))
# ---------------------------------------------------------------- the linear system by Lemma A (own implementation)
Ab = [list(r) for r in oA]; cc = list(oc); zz = list(oz); NODIST = []
rowv = {}                                       # row vectors of list items
def itemrow(it):
    t, x = it
    return x[2] if t == 'o' else rowv[('n', x)] if t == 'n' else rowv[('p', x)]
def comb(ws, items):
    n = len(cc); out = [ZERO]*n
    for wv, it in zip(ws, items):
        r = itemrow(it)
        for i in range(len(r)): out[i] = out[i]+wv*r[i]
    return out
def add_stage(y, f0, g, p, check_from=0):
    n = len(cc); m = [ZERO]*n
    for i in range(n):
        if p[i].is_zero(): continue
        dd = y-cc[i]
        if dd.contains(0): raise ArithmeticError('node equal to an earlier node on the support of m\'')
        m[i] = p[i]/dd
    NODIST.append(min((abs(y-cc[i]).lower() for i in range(n)), default=None))
    Ab.append([g[i]+sum((m[l]*Ab[l][i] for l in range(i+1, n)), ZERO) for i in range(n)]); zz.append(f0+sum((a*b for a, b in zip(m, zz)), ZERO)); cc.append(y)
    return [-t for t in m]+[arb(1)]
for kk, o in enumerate(ORD):
    y = V[iy[kk]]; g = comb([V[q] for q in iwJ[kk]], LK[kk]); p = comb([V[q] for q in iwS[kk]], LK[kk]); rowv[('n', kk)] = add_stage(y, V[iff[kk][0]], g, p)
rho = comb([V[q] for q in ic[0]], CHL[0]); rows_ch = [rho]
for i in range(1, I_+1):
    x = V[1+i]
    if i < NCH: g = comb([V[q] for q in ic[i]], CHL[i])
    else:                                      # chain closure: psi_i J on P_e from the e+1 functionals (certified square solve)
        tg = arb_mat(e+1, 1, [PS[i][q+1].v/(q+1) for q in range(e+1)]); cf = arb_mat(CL).transpose().solve(tg); items = LC+[('p', q) for q in range(1, NCH)]
        g = comb([cf[q, 0] for q in range(e+1)], items)
    prev = rows_ch[-1]+[ZERO]*(len(cc)-len(rows_ch[-1])); new = add_stage(x, PS[i][0].v, g, prev); rows_ch.append(new); rowv[('p', i)] = new
rho = rows_ch[-1]; N2 = len(cc); assert N2 == NOP+NST+I_
rs = [sum((Ab[i][j]*zz[j] for j in range(i)), ZERO)-cc[i]*zz[i] for i in range(N2)]; assert all(t.contains(0) for t in rs)
log('linear system of the second part: %d stages (15 + %d + %d); every division by (node - earlier node) certified; A z - C z contains 0 at every stage (<= %s)' % (N2, NST, I_, fmt(max(mag(t) for t in rs))))
eqn = [(i+1, j+1) for i in range(N2) for j in range(i) if (cc[i]-cc[j]).contains(0)]
log('   pairs of nodes not certified distinct: %s (all inside the opening); smallest distance of a new or chain node to an earlier node (unit s): %s; times d: %s'
    % (eqn, fmt(min(t for t in NODIST if t is not None)), fmt(min(t for t in NODIST if t is not None)*V[0])))
assert all(i <= NOP for i, j in eqn)
d, a = V[0], V[1]; marks = [ZERO, a]+[a*r for r in RAT]; X2 = [1-d*t for t in cc]
assert all(not t.contains(0) for t in rho); assert all(not (t-m).contains(0) for t in X2 for m in marks); assert all(not (marks[i]-marks[j]).contains(0) for i in range(NG) for j in range(i))
log('(H3): every entry of rho nonzero (smallest |rho_s| %s); no physical node 1 - d c_s is a mark (smallest distance %s); marks distinct (smallest distance %s)'
    % (fmt(min(abs(t).lower() for t in rho)), fmt(min(abs(t-m).lower() for t in X2 for m in marks)), fmt(min(abs(marks[i]-marks[j]).lower() for i in range(NG) for j in range(i)))))
log('   smallest |z| of the new stages (not divided by): %s' % fmt(min(abs(t).lower() for t in zz[NOP:NOP+NST])))
# ---------------------------------------------------------------- all words through length e+1 [I, consistency]
RW = []; EXP = []                       # rows and (functional, max length) to test
for kk, o in enumerate(ORD): RW.append(rowv[('n', kk)]); EXP.append(('new %d' % (kk+1), [V[q] for q in iff[kk]], o))
for i in range(1, I_+1): RW.append(rowv[('p', i)]); EXP.append(('chain %d' % i, [t.v for t in PS[i]], e+1))
rC = list(rho)
for i in range(I_+1):
    RW.append(rC); EXP.append(('rho C^%d' % i, [t.v for t in PS[I_][i:]], e if i == I_ else e+1)); rC = [a*b for a, b in zip(rC, cc)]
RM = arb_mat([r+[ZERO]*(N2-len(r)) for r in RW]); AM = arb_mat([r+[ZERO]*(N2-len(r)) for r in Ab]); worst = ZERO; cnt = 0; ctl = None
stack = [(arb_mat(N2, 1, zz), 0, arb(1))]
while stack:
    v, dg, kap = stack.pop(); vals = RM*v; cnt += 1
    for r, (name, fn, ordr) in enumerate(EXP):
        if dg <= ordr:
            t = vals[r, 0]-kap*fn[dg]
            if not t.contains(0): raise ArithmeticError('word of length %d: %s inconsistent' % (dg, name))
            worst = max(worst, mag(t))
        elif name == 'rho C^%d' % I_ and dg == e+1:
            t = abs(vals[r, 0]-kap*fn[dg]).lower(); ctl = t if ctl is None else max(ctl, t)
    if dg < e+1:
        stack.append((AM*v, dg+1, kap/(dg+1))); stack.append((arb_mat(N2, 1, [cc[i]*v[i, 0] for i in range(N2)]), dg+1, kap))
log('all %d words w with |w| <= %d: every new row (|w| <= its order), chain row (|w| <= e+1), rho C^i (|w| <= e+1, i < I; |w| <= e, i = I): r w(A,C) z - functional(w(J,t)1) contains 0 (largest %s)' % (cnt, e+1, fmt(worst)))
log('   control, rho C^%d on words of length e+1 = %d (not required by (H1)): largest certified lower bound of the defect %s' % (I_, e+1, fmt(ctl)))
log('done')
