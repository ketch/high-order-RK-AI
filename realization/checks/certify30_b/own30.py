"""Independent certificate of the second part and the join of the order-30 method with 100 stages (checker B, 2026-12-11).

Own program. It shares no code with realization/certify30/cert2.py, ballc.py/ballc.c, or realization/checks/certify28_b/own2.py.
Ball arithmetic: python-flint (arb, arb_mat). Derivatives: own forward mode (class V). Krawczyk test: own, with arb_mat.

Formulation (BUILD = realization/nonlinear/build/NOTES.md; Lemma A for linear systems = LOWER Lemma 1; Lemma D and the inclusions of
realization/certify28/NOTES.md, Section 3).  P_j: polynomials of degree <= j in s; a functional is stored by its moments.
  * Opening rows: for each j >= 7 an independent subset of the opening rows of order >= j, chosen here (greedy, rows of high order
    first); its size must be j+1-dim U(j), with dim U(7), U(8), U(9) = 2, 5, 8 (exact, exact_opening.py) and U(j) = s P_(j-1) for j >= 10.
  * Annihilators by orthogonal projection: for a list M of r functionals on P_j (Gram matrix G = M M^T regular, so M independent),
    the projector P = 1 - M^T G^(-1) M maps P_j onto U(j) = {p : nu(p) = 0 for nu in M}; the basis used is P e_i for a set T of
    monomials chosen once (pivoted Cholesky of P at the start point) and then frozen.  Independence of the basis is certified on the box.
  * New stage of order o, node y, functional f (moments f(1)..f(s^o)):
      if o-2 < 7 or dim U(o-2) = 0: basis B of U(o-1) by projection; equations f(J p) = 0 and f((s-y) p) = 0 for p in B;
      else (Lemma D): basis B = {J g_1, .., J g_m} + {P e_i : i in T'}, g_l the projection basis of U(o-2), |T'| = dim U(o-1) - m;
      equations f(J p) = 0 for all p in B, and f((s-y) p) = 0 only for p = P e_i, i in T'.  At a zero, J g_l lies in U(o-1) by the
      inclusion lemma, B is a basis (Gram matrix certified regular on the box), and f((s-y) J g_l) = 0 by Lemma D.
    (cert2.py: fit residuals on pivoted minors and left-out monomials; own2.py: pivoted kernel bases and left-out monomials.)
  * Chain: psi_I(s^i) = d^(-i) int_0^1 pi(u) (1-u)^i du with pi(u) = prod over the marks m of (u - m) (Theorem E's psi in the unit
    of the second part), psi_i(p) = psi_I(p * prod_(u > i) (s - x_u)); psi_0 kills U(e); psi_1 J kills U(e); psi_i J kills the
    annihilator of L(e) + <psi_1..psi_(i-1)> on P_e, i = 2, 3, .., until these functionals are e+1 (then certified independent).
  * Unknowns: d, a, x_1..x_I, and per new stage y, f(1)..f(s^o) (the coordinates of cert2.py, so that the boxes can be compared).
After the test, on the certified box: independence of every list and basis, the linear system of the second part by LOWER Lemma 1
(own code, every division certified), (H3), front e, all words of length <= e+1 for every new row, chain row and rho C^i [I,
consistency], the join of Theorem E (own code), the tableau enclosure, (j+1) b c^j - 1 for j < p, (p+1) b c^p - 1, and the
comparison with the exported tableau.  Output: json with the box and the tableau enclosure.

usage: python3 -B own30.py theirs|own BOX.json SECOND.json OPENING.json MARKS.json BITS R1[,R2] OUT.json [control=NAME] [nojoin]
  BOX.json: realization/certify30/data/out30/box.json (names, active set, fixed values, box of cert2.py)
  MARKS.json: pred28_exact.json (first part: ratios, A, B, mark_stages)
  theirs: the 154 coordinates fixed by cert2.py at the same exact decimal values;  own: a slice chosen here (complete pivoting of the
  row-normalized Jacobian), fixed at the midpoints of cert2.py's box rounded to 60 significant digits (another point of the family)
  control=eq:K | mark:K | x0  : negative controls (1e-40 added after Newton); each must make the Krawczyk test fail
"""
import sys, json, time
from fractions import Fraction as Fr
from math import comb, factorial
from flint import arb, arb_mat, fmpq, fmpz_poly, ctx
T0 = time.time()
def log(*a): print('[%6.0f s]' % (time.time()-T0), *a, flush=True)
MODE, BOXF, SECF, OPF, MKF, BITS, RADS, OUTF = sys.argv[1:9]; EXTRA = sys.argv[9:]
CONTROL = ''.join(t[8:] for t in EXTRA if t.startswith('control=')); NOJOIN = 'nojoin' in EXTRA
assert MODE in ('theirs', 'own'); BITS = int(BITS); ctx.prec = BITS; RADS = RADS.split(',')
QC = {}
def Q(x):
    x = Fr(x)
    if x not in QC: QC[x] = arb(fmpq(x.numerator, x.denominator))
    return QC[x]
def ball(m, r): return Q(m)+arb(0, Q(r))
def sm(x): return x.mid().str(3, radius=False) if isinstance(x, arb) else str(x)
def up(x): return abs(x).abs_upper() if isinstance(x, arb) else abs(x)
def lo(x): return abs(x).abs_lower()
def nonzero(x, what):
    if 0 in x: raise ArithmeticError('not certified nonzero: %s' % what)
    return x
# ------------------------------------------------------------------ forward mode: value x (arb) and gradient d (arb_mat 1 x NV or None)
NV = [0]
class V:
    __slots__ = ('x', 'd')
    def __init__(s, x, d=None): s.x = x; s.d = d
    def __add__(s, o):
        if not isinstance(o, V): return V(s.x+tv(o), s.d)
        if s.d is None: return V(s.x+o.x, o.d)
        return V(s.x+o.x, s.d if o.d is None else s.d+o.d)
    __radd__ = __add__
    def __neg__(s): return V(-s.x, None if s.d is None else -s.d)
    def __sub__(s, o):
        if not isinstance(o, V): return V(s.x-tv(o), s.d)
        if o.d is None: return V(s.x-o.x, s.d)
        return V(s.x-o.x, -o.d if s.d is None else s.d-o.d)
    def __rsub__(s, o): return V(tv(o)-s.x, None if s.d is None else -s.d)
    def __mul__(s, o):
        if not isinstance(o, V): c = tv(o); return V(s.x*c, None if s.d is None else s.d*c)
        if s.d is None: return V(s.x*o.x, None if o.d is None else o.d*s.x)
        if o.d is None: return V(s.x*o.x, s.d*o.x)
        return V(s.x*o.x, s.d*o.x+o.d*s.x)
    __rmul__ = __mul__
    def inv(s):
        nonzero(s.x, 'division'); q = 1/s.x; return V(q, None if s.d is None else s.d*(-q*q))
    def __truediv__(s, o):
        if not isinstance(o, V): return s*(1/tv(o))
        return s*o.inv()
def tv(c): return c if isinstance(c, arb) else Q(c)
ZERO, ONE = V(arb(0)), V(arb(1))
def C(c): return V(tv(c))
def dot(a, b):
    acc = ZERO
    for p, q in zip(a, b): acc = acc+p*q
    return acc
def gsolve(Mt, B):
    """Gauss elimination for Mt X = B (lists of V), row pivot = largest lower bound of |pivot|; raises if a pivot contains 0"""
    n = len(Mt); A = [list(Mt[i])+list(B[i]) for i in range(n)]
    for c in range(n):
        p = max(range(c, n), key=lambda i: lo(A[i][c].x)); A[c], A[p] = A[p], A[c]
        iv = A[c][c].inv(); A[c] = [t*iv for t in A[c]]
        for i in range(n):
            if i != c and not (A[i][c].d is None and A[i][c].x == 0):
                f = A[i][c]; A[i] = [t-f*u for t, u in zip(A[i], A[c])]
    return [r[n:] for r in A]
def midval(t): return (t.x if isinstance(t, V) else t).mid()
# ------------------------------------------------------------------ data
SD = json.load(open(SECF)); BX = json.load(open(BOXF)); MK = json.load(open(MKF)); OP = json.load(open(OPF))
e, I_, KD = SD['e'], SD['I'], SD['K']; n0 = KD+1; PORD = KD+e+3; ORD = [s[0] for s in SD['stages']]; NST = len(ORD); NG = n0+1-I_
assert SD['op'] == 5 and len(SD['marks']) == NG-1 and len(SD['x']) == I_ and min(ORD) >= 8
names = ['d', 'a']+['x%d' % (i+1) for i in range(I_)]
for k, o in enumerate(ORD): names += ['y%d' % (k+1)]+['f%d[%d]' % (k+1, i) for i in range(o+1)]
assert names == BX['names'], 'coordinate layout differs from box.json'
RAT = [ball(m, r) for m, r in MK['ratios']]; assert len(RAT) == NG-2
log('order %d: %d new stages of orders %s; e = %d, I = %d, n = %d, %d marks; mark ratios known to radius %s; %d bits' % (PORD, NST, ORD, e, I_, n0, NG, max(t.rad() for t in RAT).str(3, radius=False), BITS))
# the field generator k: the real root in [0.149, 0.150] of the quintic, enclosed by exact bisection (sign changes in Q)
quint = [48, -346, 72, 723, -738, 216]; pq = lambda t: sum(Fr(c)*t**i for i, c in enumerate(quint))
klo, khi = Fr(149, 1000), Fr(150, 1000); assert pq(klo)*pq(khi) < 0
assert len([r for r, m in fmpz_poly(quint).complex_roots() if abs(r.imag.mid()) < 1e-30 and 0.149 < float(r.real.mid().str(20, radius=False)) < 0.150]) == 1
while khi-klo > Fr(1, 2**(BITS+60)):
    mm = (klo+khi)/2
    if pq(klo)*pq(mm) <= 0: khi = mm
    else: klo = mm
KK = Q((klo+khi)/2)+arb(0, Q((khi-klo)/2))
def qk(l): return sum((Q(c)*KK**i for i, c in enumerate(l)), arb(0))
DISC = qk(OP['disc'][0]); assert not OP['disc'][1] and DISC > 0; SQ = DISC.sqrt()
def el(t): return qk(t[0])+SQ*qk(t[1])
orows = [(o, [el(t) for t in f], [el(t) for t in r]) for o, f, r in OP['rows']]
oA = [[el(t) for t in r] for r in OP['A']]; oc = [el(t) for t in OP['c']]; oz = [el(t) for t in OP['z']]; NO = len(oc)
assert all(all(oA[i][j] == 0 for j in range(i, NO)) for i in range(NO))
# independent subsets of the opening rows of order >= j (greedy, rows of high order first; exact dimensions from exact_opening.py)
EXPECT = {7: 2, 8: 5, 9: 8}
def opening_subset(j):
    cand = sorted([r for r in orows if r[0] >= j], key=lambda r: -r[0]); chosen = []; Bo = []
    for r in cand:
        v = [x.mid() for x in r[1][:j+1]]; nv0 = sum((x*x for x in v), arb(0)).sqrt()
        for q in Bo: sc = sum((x*y for x, y in zip(v, q)), arb(0)); v = [x-sc*y for x, y in zip(v, q)]
        nv = sum((x*x for x in v), arb(0)).sqrt()
        if nv > nv0*Q(Fr(1, 10**30)): chosen.append(r); Bo.append([x/nv for x in v])
    dimU = j+1-len(chosen); assert dimU == EXPECT.get(j, j), (j, dimU)
    Mt = [[V(x) for x in t[1][:j+1]] for t in chosen]; gsolve([[dot(p, q) for q in Mt] for p in Mt], [[ONE]]*len(Mt))   # Gram regular [I]
    return chosen
OSUB = {j: opening_subset(j) for j in range(7, e+3)}
log('opening: %d stages, %d rows; independent subsets of the rows of order >= j (Gram matrices certified regular): sizes %s' % (NO, len(orows), {j: len(v) for j, v in OSUB.items()}))
OSV = {j: [[V(x) for x in r[1]] for r in v] for j, v in OSUB.items()}
inc0 = arb(0)
for j in range(8, 11):                                      # [I, consistency] J U_0(j-1) and s U_0(j-1) lie in U_0(j) (exact: exact_opening.py)
    Mt = [f[:j] for f in OSV[j-1]]; r_ = len(Mt); Gm = [[dot(p, q) for q in Mt] for p in Mt]; Zm = gsolve(Gm, Mt)
    Pm = [[(ONE if a_ == b_ else ZERO)-dot([Mt[t][a_] for t in range(r_)], [Zm[t][b_] for t in range(r_)]) for b_ in range(j)] for a_ in range(j)]
    for c_ in range(j):
        p = [Pm[a_][c_] for a_ in range(j)]
        for q in ([ZERO]+[p[i]*Fr(1, i+1) for i in range(j)], [ZERO]+p):
            for nu in OSV[j]: t = dot(nu[:j+1], q).x; assert 0 in t, ('inclusion', j); inc0 = max(inc0, up(t))
log('   [I, consistency] J U_0(j-1) and s U_0(j-1) are killed by the opening subset of order >= j, j = 8, 9, 10 (all balls contain 0, largest %s)' % inc0.str(3, radius=False))
# ------------------------------------------------------------------ the system
def unpack(v):
    d, a = v[0], v[1]; xs = v[2:2+I_]; k = 2+I_; st = []
    for o in ORD: st.append((v[k], v[k+1:k+2+o])); k += o+2
    assert k == len(v); return d, a, xs, st
RATIOS = list(RAT)
def marks_of(a): return [ZERO, a]+[a*V(t) for t in RATIOS]
def polymul(p, q):
    out = [ZERO]*(len(p)+len(q)-1)
    for i, s in enumerate(p):
        for j, t in enumerate(q): out[i+j] = out[i+j]+s*t
    return out
BETA = {}
def psis(d, a, xs):
    """moments of psi_0..psi_I; psi_I(s^i) = d^(-i) sum_k C(i,k) (-1)^k int_0^1 u^k pi(u) du, pi(u) = prod (u - m)"""
    pi = [ONE]
    for m in marks_of(a): pi = polymul(pi, [-m, ONE])
    NM_ = e+I_+2; W = [dot(pi, [C(Fr(1, j+k+1)) for j in range(len(pi))]) for k in range(NM_)]
    di = d.inv(); pw = ONE; psiI = []
    for i in range(NM_):
        psiI.append(dot([C(comb(i, k)*(-1)**k) for k in range(i+1)], W[:i+1])*pw); pw = pw*di
    out = {I_: psiI}; q = [ONE]
    for i in range(I_-1, -1, -1):
        q = polymul(q, [-xs[i], ONE])            # prod_(u > i) (s - x_u), x_u = xs[u-1]
        out[i] = [dot(q, psiI[k:k+len(q)]) for k in range(NM_-len(q)+1)]
    return [out[i] for i in range(I_+1)]
FROZ = {}
def pchol(Pm, k, base=None):
    """k columns of the projector Pm (midpoints) by pivoted Cholesky, after the vectors in base (if any) have been projected out"""
    n = len(Pm); cols = [[Pm[r][c] for r in range(n)] for c in range(n)]; B = [list(b) for b in (base or [])]; Bo = []
    for b in B:
        for q in Bo: s = sum((x*y for x, y in zip(b, q)), arb(0)); b = [x-s*y for x, y in zip(b, q)]
        nb = sum((x*x for x in b), arb(0)).sqrt(); Bo.append([x/nb for x in b])
    def resid(v):
        for q in Bo: s = sum((x*y for x, y in zip(v, q)), arb(0)); v = [x-s*y for x, y in zip(v, q)]
        return v
    out = []
    for _ in range(k):
        best = max((c for c in range(n) if c not in out), key=lambda c: sum((x*x for x in resid(cols[c])), arb(0)).mid())
        v = resid(cols[best]); nv = sum((x*x for x in v), arb(0)).sqrt(); assert nv > Q(Fr(1, 10**30)); Bo.append([x/nv for x in v]); out.append(best)
    return sorted(out)
def projbasis(F, j, key, dim, base=None):
    """dim vectors P e_i (i in a frozen set) of the projector onto the annihilator of the functionals F on P_j"""
    Mt = [list(f[:j+1]) for f in F]; r = len(Mt)
    if r == 0: Pm = [[ONE if a == b else ZERO for b in range(j+1)] for a in range(j+1)]
    else:
        G = [[None]*r for _ in range(r)]
        for p in range(r):
            for q in range(p, r): G[p][q] = G[q][p] = dot(Mt[p], Mt[q])
        Z = gsolve(G, Mt)                                       # Z = G^(-1) M
        Pm = [[(ONE if a == b else ZERO)-dot([Mt[t][a] for t in range(r)], [Z[t][b] for t in range(r)]) for b in range(j+1)] for a in range(j+1)]
    if key not in FROZ: FROZ[key] = pchol([[midval(t) for t in row] for row in Pm], dim, None if base is None else [[midval(t) for t in b] for b in base])
    return [[Pm[a][i] for a in range(j+1)] for i in FROZ[key]]
def Lf(st, k, j): return OSV[j]+[st[l][1] for l in range(k) if ORD[l] >= j]
def Jpoly(g): return [ZERO]+[g[i]*Fr(1, i+1) for i in range(len(g))]
def fJ(f, p): return dot([f[i+1]*Fr(1, i+1) for i in range(len(p))], p)
def fS(f, y, p): return dot([f[i+1]-y*f[i] for i in range(len(p))], p)
def fv(f, p): return dot(f[:len(p)], p)
INFO = []; EQP = [None]
def stage_bases(st, k):
    o = ORD[k]; L1 = Lf(st, k, o-1); dimU = o-len(L1); assert dimU > 0
    m = 0
    if o-2 >= 7:
        L2 = Lf(st, k, o-2); m = (o-1)-len(L2)
    if m > 0:
        G = projbasis(L2, o-2, ('g', k), m); JG = [Jpoly(g) for g in G]
        rest = projbasis(L1, o-1, ('u', k), dimU-m, base=JG); return JG, rest, L1, G
    return [], projbasis(L1, o-1, ('u', k), dimU), L1, []
def system(v, info=None):
    d, a, xs, st = unpack(v); eq = []
    for k, o in enumerate(ORD):
        y, f = st[k]; JG, rest, _, _ = stage_bases(st, k)
        eqk = [fJ(f, p) for p in JG+rest]+[fS(f, y, p) for p in rest]
        if info is not None: info.append(('stage %d' % (k+1), o, len(JG)+len(rest), len(JG), len(eqk)))
        eq += eqk
    ps = psis(d, a, xs); Le = Lf(st, NST, e); Lc = list(Le)
    B = projbasis(Lc, e, ('c', 1), e+1-len(Lc)); eq += [fv(ps[0], p) for p in B]+[fJ(ps[1], p) for p in B]
    if info is not None: info.append(('chain 0,1', e, len(B), 0, 2*len(B)))
    for i in range(2, I_+1):
        Lc = Lc+[ps[i-1][:e+1]]
        if len(Lc) == e+1: break
        B = projbasis(Lc, e, ('c', i), e+1-len(Lc)); eq += [fJ(ps[i], p) for p in B]
        if info is not None: info.append(('chain %d' % i, e+1, len(B), 0, len(B)))
    if CONTROL.startswith('eq:') and EQP[0]: q = int(CONTROL[3:])-1; eq[q] = eq[q]+Q(Fr(1, 10**40))
    return eq
# ------------------------------------------------------------------ start point, slice
Zc = [ball(m, r) for m, r in BX['box']]                       # cert2.py's box (active: balls; fixed: exact decimals)
FIXED = {names.index(k): s for k, s in BX['fixed'].items()}
start = [Q(Fr(m)) for m, r in BX['box']]
for i, s_ in FIXED.items(): start[i] = Q(Fr(s_)); assert 0 in start[i]-Zc[i], names[i]
info = []; f0 = system([V(t) for t in start], info); NEQ = len(f0)
log('equations %d (Lemma D: %d multiplication equations replaced by the basis vectors J g), coordinates %d; max|F| at the midpoints of cert2.py\'s box %s' % (NEQ, sum(t[3] for t in info), len(names), max(up(t.x) for t in f0).str(3, radius=False)))
for t in info: print('      %-10s order %2d  dim U %2d  (J g: %d)  equations %2d' % t)
if MODE == 'theirs':
    act = [names.index(k) for k in BX['active']]; base = list(start)
    for i, s in FIXED.items(): base[i] = Q(Fr(s))
else:
    import mpmath
    mpmath.mp.dps = 60; base = [Q(Fr(mpmath.nstr(mpmath.mpf(m), 60, strip_zeros=False))) for m, r in BX['box']]
    N_ = len(names); NV[0] = N_; vv = []
    for i, t in enumerate(start):
        g = arb_mat(1, N_); g[0, i] = arb(1); vv.append(V(t, g))
    Jf = system(vv); Jm = [[mpmath.mpf(t.d[0, j].mid().str(80, radius=False)) if t.d is not None else mpmath.mpf(0) for j in range(N_)] for t in Jf]
    Jm = [[x/mpmath.sqrt(mpmath.fsum(y*y for y in r)) for x in r] for r in Jm]; rows = list(range(NEQ)); cols = list(range(N_)); act = []; pv = []
    for _ in range(NEQ):
        i, j = max(((i, j) for i in rows for j in cols), key=lambda t: abs(Jm[t[0]][t[1]])); act.append(j); pv.append(abs(Jm[i][j])); rows.remove(i); cols.remove(j)
        for r in rows:
            fc = Jm[r][j]/Jm[i][j]
            if fc: Jm[r] = [x-fc*y for x, y in zip(Jm[r], Jm[i])]
    act = sorted(act); same = len(set(act) & set(names.index(k) for k in BX['active']))
    log('own slice (complete pivoting of the row-normalized Jacobian, 60 digits): pivots %s .. %s; %d of %d active coordinates also active in cert2.py' % (mpmath.nstr(pv[0], 3), mpmath.nstr(pv[-1], 3), same, len(act)))
    log('   fixed here (%d): %s' % (len(names)-len(act), ' '.join(names[i] for i in range(len(names)) if i not in act)))
NA = len(act); assert NA == NEQ, (NA, NEQ); NV[0] = NA
def F(w, grad):
    z = [V(t) for t in base]
    for n_, (i, t) in enumerate(zip(act, w)):
        if grad: g = arb_mat(1, NA); g[0, n_] = arb(1); z[i] = V(t, g)
        else: z[i] = V(t)
    return system(z)
def jac(w):
    f = F(w, True); Jm = arb_mat(NEQ, NA)
    for i, t in enumerate(f):
        if t.d is not None:
            for j in range(NA): Jm[i, j] = t.d[0, j]
    return [t.x for t in f], Jm
# ------------------------------------------------------------------ Newton (marks at their midpoints), Krawczyk (marks as balls)
w = [base[i] for i in act]; RATIOS[:] = [t.mid() for t in RAT]; prevs = None
for it in range(8):
    fx, Jm = jac(w); step = Jm.mid().solve(arb_mat(NEQ, 1, [t.mid() for t in fx]))
    w = [(w[i]-step[i, 0]).mid() for i in range(NA)]
    mf, ms_ = max(up(t.mid()) for t in fx), max(up(step[i, 0].mid()) for i in range(NA))
    log('Newton %d: max|F| %s, max|step| %s' % (it, mf.str(3, radius=False), ms_.str(3, radius=False)))
    if it >= 2 and (ms_ < Q(Fr(1, 10**(BITS*3//10))) or ms_*Q(10**20) > prevs): break      # converged, or at the noise floor
    prevs = ms_
dist = max(up(w[n_]-Q(Fr(BX['box'][i][0]))) for n_, i in enumerate(act))
log('distance of the Newton zero from the midpoints of cert2.py\'s box (active coordinates): %s' % dist.str(3, radius=False))
RATIOS[:] = RAT; EQP[0] = True
if CONTROL.startswith('mark:'): q = int(CONTROL[5:])-1; RATIOS[q] = RATIOS[q]+Q(Fr(1, 10**40))
if CONTROL == 'x0': w[7] = w[7]+Q(Fr(1, 10**40))
def krawczyk(x0, rs):
    r = Q(Fr(rs)); _, J0 = jac(x0); Y = J0.mid().inv().mid()
    fx = F(x0, False); f0m = arb_mat(NA, 1, [t.x for t in fx])
    X = [t+arb(0, r) for t in x0]; _, JX = jac(X)
    Mm = arb_mat(NA, NA)
    for i in range(NA): Mm[i, i] = arb(1)
    Mm = Mm-Y*JX; Kv = -(Y*f0m)+Mm*arb_mat(NA, 1, [arb(0, r)]*NA)
    img = max(up(Kv[i, 0]) for i in range(NA)); nrm = max(sum((up(Mm[i, j]) for j in range(NA)), arb(0)) for i in range(NA))
    ok = all(up(Kv[i, 0]) < r for i in range(NA))
    log('Krawczyk n = %d, radius %s: max|K(X) - x0| <= %s, row norm of 1 - Y F\'(X) <= %s: %s' % (NA, rs, img.str(3, radius=False), nrm.str(3, radius=False), 'PASSED' if ok else 'FAILED'))
    if not ok: raise ArithmeticError('Krawczyk test failed')
    return [x0[i]+Kv[i, 0] for i in range(NA)]
try:
    for rs in RADS: box = krawczyk(w, rs)
except ArithmeticError as x:
    log('REJECTED:', x)
    if CONTROL: log('control %s: rejected, as it should be' % CONTROL); sys.exit(0)
    raise
if CONTROL: log('control %s: the test PASSED (this control should have been rejected)' % CONTROL); sys.exit(2)
Z = list(base)
for i, t in zip(act, box): Z[i] = t
log('certified box: largest radius %s' % max(t.rad() for t in Z).str(3, radius=False))
bad = [names[i] for i in range(len(names)) if 0 not in Z[i]-Zc[i]]
dz = max(up(Z[i].mid()-Zc[i].mid()) for i in range(len(names)))
if MODE == 'theirs':
    log('comparison with cert2.py\'s box (box.json): %d of %d coordinates overlap; largest distance of the midpoints %s' % (len(names)-len(bad), len(names), dz.str(3, radius=False)))
    assert not bad, bad
else: log('distance of this zero from cert2.py\'s zero (another point of the family): %s' % dz.str(3, radius=False))
# ------------------------------------------------------------------ on the box: lists, bases, Lemma D
ZV = [V(t) for t in Z]; d, a, xs, st = unpack(ZV)
def gram_regular(vecs, what):
    G = [[dot(p, q) for q in vecs] for p in vecs]; gsolve(G, [[ONE] for _ in vecs])
incl = arb(0)
for k, o in enumerate(ORD):
    JG, rest, L1, Gb = stage_bases(st, k)
    gram_regular([f[:o] for f in L1], 'L(%d)' % (o-1)); gram_regular(JG+rest, 'basis of U(%d)' % (o-1))
    for p in JG+rest:
        for nu in L1: t = fv(nu, p).x; assert 0 in t; incl = max(incl, up(t))
    if JG:
        gram_regular([f[:o-1] for f in Lf(st, k, o-2)], 'L(%d)' % (o-2)); gram_regular(Gb, 'basis of U(%d)' % (o-2))
        log('Lemma D at new stage %d (order %d): dim U(%d) = %d; basis of U(%d) = J U(%d) + %d projected monomials, certified independent' % (k+1, o, o-2, len(Gb), o-1, o-2, len(rest)))
log('every list L(j) and every basis used is certified independent on the box; every functional of L(o-1) kills every basis vector of U(o-1), J g included (all balls contain 0; largest %s)' % incl.str(3, radius=False))
ps = psis(d, a, xs); Lc = Lf(st, NST, e)+[ps[i][:e+1] for i in range(1, I_)]; Lc = Lc[:e+1]; assert len(Lc) == e+1
gram_regular(Lc, 'chain'); log('chain: L(%d) + psi_1..psi_%d = %d functionals, certified independent on P_%d (so the last chain stage needs no equation)' % (e, e+1-len(Lf(st, NST, e)), e+1, e))
# ------------------------------------------------------------------ the linear system of the second part (LOWER Lemma 1; own code)
At = [[V(x) for x in r] for r in oA]; ct = [V(x) for x in oc]; zt = [V(x) for x in oz]
def pad(r, n): return list(r)+[ZERO]*(n-len(r))
avail = {j: [(r[0], [V(x) for x in r[1]], [V(x) for x in r[2]]) for r in OSUB[j]] for j in range(7, e+3)}
WORST = [arb(0)]; SEP = [None]
def combo(rows, j, tg):
    """coefficients W with sum W_l nu_l = tg on P_j (square solve on monomials chosen at the midpoint, the others checked to contain 0)"""
    Mt = [[r[1][i] for r in rows] for i in range(j+1)]; nr = len(rows)
    Mm = [[float(midval(t).str(20, radius=False)) for t in row] for row in Mt]
    sel = []; Mw = [list(row) for row in Mm]
    for c in range(nr):
        i = max((i for i in range(j+1) if i not in sel), key=lambda i: abs(Mw[i][c])); sel.append(i)
        for i2 in range(j+1):
            if i2 not in sel and Mw[i][c] != 0: f = Mw[i2][c]/Mw[i][c]; Mw[i2] = [x-f*y for x, y in zip(Mw[i2], Mw[i])]
    W = [t[0] for t in gsolve([Mt[i] for i in sel], [[tg[i]] for i in sel])]
    for i in range(j+1):
        res = dot(W, Mt[i])-tg[i]
        if 0 not in res.x: raise ArithmeticError('combination inconsistent')
        WORST[0] = max(WORST[0], up(res.x))
    n = len(ct); return [dot(W, [pad(r[2], n)[s] for r in rows]) for s in range(n)]
def add_stage(o, y, f, rows, p=None):
    """LOWER Lemma 1: g = row for f J, p = row for f((s-y) .) (both of order o-1), m = p/(y - c), A-row g + m A, zt = f(1) + m zt, row delta - m"""
    n = len(ct); g = combo(rows, o-1, [f[i+1]*Fr(1, i+1) for i in range(o)])
    if p is None: p = combo(rows, o-1, [f[i+1]-y*f[i] for i in range(o)])
    p = pad(p, n); m = []
    for s in range(n):
        dd = y-ct[s]; SEP[0] = lo(dd.x) if SEP[0] is None else min(SEP[0], lo(dd.x)); m.append(p[s]/dd)
    arow = [g[i]+dot(m, [At[l][i] for l in range(n)]) for i in range(n)]
    zs = f[0]+dot(m, zt); assert 0 in (dot(arow, zt)-y*zs).x, 'A zt = C zt fails'
    for r in At: r.append(ZERO)
    At.append(arow+[ZERO]); ct.append(y); zt.append(zs)
    return (o, f, [-t for t in m]+[ONE])
newrows = []
for k, o in enumerate(ORD):
    y, f = st[k]; nr = add_stage(o, y, f, avail[o-1]); newrows.append(nr)
    for j in avail:
        if j <= o: avail[j].append(nr)
Te = list(avail[e]); assert len(Te) == len(Lf(st, NST, e))
rho = combo(Te, e, ps[0][:e+1]); chain = []
for i in range(1, I_+1):
    nr = add_stage(e+1, xs[i-1], ps[i][:e+2], Te[:e+1], p=rho); Te.append(nr); chain.append(nr); rho = nr[2]
n2 = len(ct); rho = pad(rho, n2)
H = [combo(Te[:e+1], e, [ONE if i == q else ZERO for i in range(e+1)]) for q in range(e+1)]
log('linear system of the second part: %d stages (%d opening + %d new + %d chain); front e = %d: %d rows of order >= %d independent on P_%d (certified solves); overdetermined combinations consistent (all contain 0, <= %s)' % (n2, NO, NST, I_, e, e+1, e, e, WORST[0].str(3, radius=False)))
log('   every new node differs from every earlier node (all divisions certified); smallest |c_s - y| %s (unit of the second part); smallest |zt| of a new stage %s (never divided by)' % (SEP[0].str(3, radius=False), min(lo(t.x) for t in zt[NO:]).str(3, radius=False)))
marks = marks_of(a); X2 = [1-d*t for t in ct]
for t in rho: nonzero(t.x, 'rho')
for t in X2:
    for m in marks: nonzero((t-m).x, 'node - mark')
for i in range(NG):
    for j in range(i): nonzero((marks[i]-marks[j]).x, 'marks')
pairs = [(i+1, j+1) for i in range(n2) for j in range(i) if 0 in (ct[i]-ct[j]).x]; assert all(i <= NO for i, j in pairs)
log('   (H3): all %d entries of rho nonzero (smallest %s); no physical node 1 - d c_s is a mark (smallest distance %s); marks distinct (%s); equal nodes only inside the opening %s; other nodes (physical) >= %s apart' % (n2, min(lo(t.x) for t in rho).str(3, radius=False), min(lo((t-m).x) for t in X2 for m in marks).str(3, radius=False), min(lo((marks[i]-marks[j]).x) for i in range(NG) for j in range(i)).str(3, radius=False), pairs, min(lo(((ct[i]-ct[j])*d).x) for i in range(n2) for j in range(i) if (i+1, j+1) not in pairs).str(3, radius=False)))
# words: all w of length <= e+1 (letters A -> J, C -> t); r w(At, Ct) zt = nu(w(J, t) 1) for |w| <= order of the row  [I, consistency]
ctx.prec = min(BITS, 1200)
Am = arb_mat(n2, n2, [At[i][j].x for i in range(n2) for j in range(n2)]); Cv = [t.x for t in ct]
checks = [('new %d' % (k+1), o, [t.x for t in f], [t.x for t in pad(r, n2)]) for k, (o, f, r) in enumerate(newrows)]
checks += [('chain %d' % (i+1), e+1, [t.x for t in f], [t.x for t in pad(r, n2)]) for i, (o, f, r) in enumerate(chain)]
checks += [('rho C^%d' % i, e+1 if i < I_ else e, [t.x for t in ps[I_][i:]], [rho[s].x*Cv[s]**i for s in range(n2)]) for i in range(I_+1)]
checks += [('H_%d' % q, e, [arb(int(i == q)) for i in range(e+2)], [t.x for t in H[q]]) for q in range(e+1)]
Rm = arb_mat(len(checks), n2, [x for c in checks for x in c[3]])
worst_w = arb(0); ctrl = arb(0); nwords = 0; stack = [(arb_mat(n2, 1, [t.x for t in zt]), Fr(1), 0)]
while stack:
    vec, co, Lw = stack.pop(); vals = Rm*vec; nwords += 1
    for ci, (nm, o, fun, _) in enumerate(checks):
        if Lw <= o:
            dv = vals[ci, 0]-Q(co)*fun[Lw]
            if 0 not in dv: raise ArithmeticError('word of length %d fails for %s' % (Lw, nm))
            worst_w = max(worst_w, up(dv))
        elif nm == 'rho C^%d' % I_ and Lw == e+1: ctrl = max(ctrl, lo(vals[ci, 0]-Q(co)*fun[Lw]))
    if Lw <= e:
        stack.append((Am*vec, co/(Lw+1), Lw+1)); stack.append((arb_mat(n2, 1, [Cv[s_]*vec[s_, 0] for s_ in range(n2)]), co, Lw+1))
log('[I, consistency] all %d words of length <= %d: every new row, chain row, rho C^i (i = 0..%d; (H1), (H2)) and coefficient row H_q gives its functional on every word up to its order; all balls contain 0 (largest %s)' % (nwords, e+1, I_, worst_w.str(3, radius=False)))
log('   control: rho C^%d on words of length %d (not required): largest lower bound of a defect %s (> 0: some word certainly fails)' % (I_, e+1, ctrl.str(3, radius=False)))
ctx.prec = BITS
res = {'mode': MODE, 'names': names, 'active': [names[i] for i in act],
       'box': [[t.mid().str(700, radius=False), (t.rad()+abs(t.mid())*Q(Fr(1, 10**698))).str(5, radius=False)] for t in Z]}
if NOJOIN: json.dump(res, open(OUTF, 'w')); log('written', OUTF, '(no join)'); sys.exit()
# ------------------------------------------------------------------ the join (Theorem E of BUILD; own code). Vectors over k_1..k_n.
PA = [[ball(m, r) for m, r in row] for row in MK['A']]; PB = [[ball(m, r) for m, r in row] for row in MK['B']]; MS = MK['mark_stages']
n1 = len(PA); n = n1+n2; assert len(PB) == n0 and len(MS) == NG and all(len(r) == n1 for r in PB)
ax, dx_ = a.x, d.x; mk = [t.x for t in marks]
def zv(): return [arb(0)]*n
def lin(*terms):
    out = zv()
    for c, v in terms:
        for i, t in enumerate(v):
            if i < n: out[i] = out[i]+c*t
    return out
def unit(i): v = zv(); v[i] = arb(1); return v
U1 = [[ax*t for t in r]+[arb(0)]*(n-len(r)) for r in PA]               # first part: physical A = a * PA
def Y0(t): return lin(*[(ax*(t/ax)**(q+1)/(q+1), PB[q]) for q in range(n0)])
def dY0(t): return lin(*[((t/ax)**q, PB[q]) for q in range(n0)])
def pmul(p, q):
    out = [arb(0)]*(len(p)+len(q)-1)
    for i, s in enumerate(p):
        for j, t in enumerate(q): out[i+j] += s*t
    return out
def pev(p, t): return sum((c*t**i for i, c in enumerate(p)), arb(0))
LAG = []
for i in range(NG):
    p = [arb(1)]
    for j in range(NG):
        if j != i: p = pmul(p, [-mk[j]/(mk[i]-mk[j]), 1/(mk[i]-mk[j])])
    LAG.append(p)
dLAG = [[c*k for k, c in enumerate(p)][1:] for p in LAG]; JLAG = [[arb(0)]+[c/(k+1) for k, c in enumerate(p)] for p in LAG]
for i in range(NG):
    for j in range(NG): assert 0 in pev(LAG[i], mk[j])-int(i == j)
gap = [lin((arb(1), U1[MS[i]]), (arb(-1), Y0(mk[i]))) for i in range(NG)]
def Y(t): return lin((arb(1), Y0(t)), *[(pev(LAG[i], t), gap[i]) for i in range(NG)])
def dY(t): return lin((arb(1), dY0(t)), *[(pev(dLAG[i], t), gap[i]) for i in range(NG)])
Fm = [lin((arb(1), unit(MS[i])), (arb(-1), dY(mk[i]))) for i in range(NG)]          # F(m_i) = k at the mark stage - Y'(m_i)
def Fpi(t): return lin(*[(pev(LAG[i], t), Fm[i]) for i in range(NG)])
def beta(q, p): return sum((c*Q(Fr(factorial(q)*factorial(k), factorial(q+k+1))) for k, c in enumerate(p)), arb(0))   # int_0^1 (1-t)^q p(t) dt
intF = lin(*[(beta(0, LAG[i]), Fm[i]) for i in range(NG)])                          # <F_pi>
JF = [lin(*[(beta(q, JLAG[i]), Fm[i]) for i in range(NG)]) for q in range(e+1)]     # <(1-t)^q J F_pi>
Atx = [[t.x for t in r] for r in At]; ztx = [t.x for t in zt]; rhox = [t.x for t in rho]; Hx = [[t.x for t in r] for r in H]
AA = [list(r) for r in U1]; G = {}
for s in reversed(range(n2)):
    X = 1-dx_*ct[s].x; piX = arb(1)
    for m in mk: piX *= X-m
    zs = rhox[s]/piX; pos = len(AA)
    ws = lin(*[(Hx[q][s]*dx_**(-q), JF[q]) for q in range(e+1)], *[(dx_*Atx[l][s], G[l]) for l in range(s+1, n2)])
    u = lin((arb(1), Y(X)), (1/zs, ws))
    assert all(t.is_zero() for t in u[pos:]), 'stage depends on itself or later stages'
    AA.append(u[:pos]+[arb(0)]*(n-pos))
    G[s] = lin((zs, unit(pos)), (-zs, dY(X)), (-zs, Fpi(X)))
bb = lin((arb(1), Y(arb(1))), (arb(1), intF), *[(ztx[s], G[s]) for s in range(n2)])
assert len(AA) == n and all(all(AA[i][j].is_zero() for j in range(i, n)) for i in range(n))
cc = [sum(r, arb(0)) for r in AA]
maxa = max(up(t) for r in AA for t in r); maxb = max(up(t) for t in bb); rad = max(max(t.rad() for r in AA for t in r), max(t.rad() for t in bb))
log('join: %d stages (%d + %d), strictly lower triangular; largest radius %s; max|a| %s, max|b| %s' % (n, n1, n2, rad.str(3, radius=False), maxa.str(3, radius=False), maxb.str(3, radius=False)))
cond = [(j+1)*sum((bb[i]*cc[i]**j for i in range(n)), arb(0))-1 for j in range(PORD+1)]
okc = all(0 in t for t in cond[:PORD])
log('   (j+1) b c^j - 1, j = 0..%d: every ball contains 0: %s (largest %s);  %d b c^%d - 1 = %s: %s' % (PORD-1, okc, max(up(t) for t in cond[:PORD]).str(3, radius=False), PORD+1, PORD, cond[PORD].str(12), 'certified nonzero' if 0 not in cond[PORD] else 'NOT certified nonzero'))
assert okc and 0 not in cond[PORD]
res['tableau'] = {'A': [[[t.mid().str(400, radius=False), (t.rad()+abs(t.mid())*Q(Fr(1, 10**398))).str(5, radius=False)] for t in r[:i]] for i, r in enumerate(AA)],
                  'b': [[t.mid().str(400, radius=False), (t.rad()+abs(t.mid())*Q(Fr(1, 10**398))).str(5, radius=False)] for t in bb]}
json.dump(res, open(OUTF, 'w')); log('written', OUTF)
