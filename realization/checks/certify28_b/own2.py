"""Independent certificate of the second part of the order-28 method with 89 stages (checker B, 2026-12-11).

Own program; it shares no code with realization/certify28/cert2.py or ballc.py/ballc.c. Ball arithmetic: python-flint (arb, arb_mat).
Derivatives: own forward mode (class D: value and gradient row). Krawczyk test: own implementation with arb_mat.

Formulation (BUILD = realization/nonlinear/build/NOTES.md, Lemma A for linear systems = LOWER Lemma 1; NOTES of certify28, Sec. 2-3):
  * opening: the functionals of ALL rows of opening28.json of order >= j are read; an independent subset spanning them on P_j is
    chosen here (own rule; its size must be j+1-dim U(j) with dim U(7), U(8), U(9) = 2, 5, 8 from the exact check exact_opening.py);
  * new stage of order o, node y, functional f (moments f(1..s^o)): f(J p) = 0 and f((s-y) p) = 0 for p in a basis of
    U(o-1) = annihilator in P_(o-1) of L(o-1) (opening subset + earlier new stages of order >= o-1). The basis is an explicit kernel
    basis (pivot monomials chosen once, by complete pivoting on midpoints, then frozen).
    Lemma D: if o-2 >= 7 and m = dim U(o-2) > 0, the multiplication equations at m free monomials S are left out; S is chosen (own rule:
    complete pivoting) so that the m x m matrix of the coefficients of J g_l (g_l: basis of U(o-2)) at S is regular (checked on the box).
  * chain: psi_I(p) = int_0^1 prod_marks (1-t-m) p(t/d) dt, psi_(i-1) = psi_i((s-x_i) .); psi_0 and psi_1 J kill U(e);
    psi_i J kills the annihilator of L(e) + <psi_1..psi_(i-1)> on P_e, i = 2, 3, ... until these functionals span P_e^*.
  * unknowns: d, a, x_1..x_I, and per new stage y, f(1), ..., f(s^o) (same coordinates as cert2.py); a slice fixes the others.
Slices: 'theirs' = the 95 coordinates fixed by cert2.py at the same exact dyadic values (from fixed28.json, written by rerun_cert2.py);
        'own' = 95 coordinates chosen here by complete pivoting of the row-normalized Jacobian at 100 digits, fixed at the midpoints
        of cert2's certified box rounded to 60 significant digits (a different point of the solution family).
After the Krawczyk test (marks as balls), on the certified box: Lemma-D minors; the linear system of the second part built by
LOWER Lemma 1 (own implementation; every division certified); distinct nodes; front e (e+1 independent rows of order >= e);
(H3); and [consistency, ball arithmetic] all words of length <= 13 for every new row, chain row and rho C^i ((H1), (H2)).

usage: python3 -B own2.py theirs|own FIXED28.json SECOND.json OPENING.json MARKS.json BITS RADIUS[,RADIUS2] OUT.json [control=NAME]
  FIXED28.json: output of rerun_cert2.py (exact V0, active set and certified box of cert2.py);  MARKS.json: pred28_fixed.json.
  negative controls (each must make the Krawczyk test fail): control=eq:K (add 1e-40 to equation K), control=mark:K (add 1e-40 to
  mark ratio K after Newton), control=x0 (add 1e-40 to one coordinate of the center)
"""
import sys, json, time
from fractions import Fraction as Fr
from flint import arb, arb_mat, fmpq, fmpz_poly, ctx
T0 = time.time()
def log(*a): print('[%5.0f s]' % (time.time()-T0), *a, flush=True)
MODE, FIXF, SECF, OPF, MKF, BITS, RADS, OUTF = sys.argv[1:9]; CONTROL = sys.argv[9][8:] if len(sys.argv) > 9 else ''
assert MODE in ('theirs', 'own'); BITS = int(BITS); ctx.prec = BITS; RADS = RADS.split(',')
def Q(x):
    x = Fr(x); return arb(fmpq(x.numerator, x.denominator))
def ball(m, r): return Q(m)+arb(0, Q(r)) if Fr(r) != 0 else Q(m)
def nz(x):
    if 0 in x: raise ArithmeticError('ball contains 0')
    return x
# ---------------------------------------------------------------- forward-mode derivatives
NV = 0
class D:
    __slots__ = ('v', 'g')
    def __init__(s, v, g=None): s.v = v; s.g = g
    def __add__(s, o):
        o = cv(o); g = s.g if o.g is None else (o.g if s.g is None else s.g+o.g); return D(s.v+o.v, g)
    __radd__ = __add__
    def __neg__(s): return D(-s.v, None if s.g is None else s.g*arb(-1))
    def __sub__(s, o): return s+(-cv(o))
    def __rsub__(s, o): return cv(o)+(-s)
    def __mul__(s, o):
        o = cv(o)
        if s.g is None: g = None if o.g is None else o.g*s.v
        elif o.g is None: g = s.g*o.v
        else: g = s.g*o.v+o.g*s.v
        return D(s.v*o.v, g)
    __rmul__ = __mul__
    def __truediv__(s, o):
        o = cv(o); nz(o.v); q = s.v/o.v
        if o.g is None: g = None if s.g is None else s.g*(1/o.v)
        else: g = ((o.g*(-q)) if s.g is None else (s.g+o.g*(-q)))*(1/o.v)
        return D(q, g)
    def __rtruediv__(s, o): return cv(o)/s
def cv(x):
    if isinstance(x, D): return x
    if isinstance(x, arb): return D(x)
    return D(Q(x))
ZERO, ONE = cv(0), cv(1)
def dot(a, b):
    s = ZERO
    for x, y in zip(a, b): s = s+x*y
    return s
def solve(M, B):
    """M X = B (lists of D), Gauss-Jordan, pivot = largest lower bound of |pivot|; fails if every candidate contains 0"""
    n = len(M); m = len(B[0]); T = [list(M[i])+list(B[i]) for i in range(n)]
    for c in range(n):
        p = max(range(c, n), key=lambda i: T[i][c].v.abs_lower()); nz(T[p][c].v); T[c], T[p] = T[p], T[c]
        inv = ONE/T[c][c]; T[c] = [x*inv for x in T[c]]
        for i in range(n):
            if i != c: f = T[i][c]; T[i] = [x-f*y for x, y in zip(T[i], T[c])]
    return [r[n:] for r in T]
def midf(x): return float(x.v.mid().str(20, radius=False)) if isinstance(x, D) else float(x.mid().str(20, radius=False))
def choose_cols(M, k):
    """k independent columns of the k x n matrix M (midpoints, complete pivoting); frozen by the caller"""
    A = [[midf(x) for x in r] for r in M]; rows = list(range(len(A))); cols = list(range(len(A[0]))); out = []
    for _ in range(k):
        i, j = max(((i, j) for i in rows for j in cols), key=lambda t: abs(A[t[0]][t[1]])); assert A[i][j] != 0
        out.append(j); rows.remove(i); cols.remove(j)
        for r in rows:
            f = A[r][j]/A[i][j]; A[r] = [x-f*y for x, y in zip(A[r], A[i])]
    return sorted(out)
FROZEN = {}
def kernel(F, j, key):
    """basis of {p in P_j : nu(p) = 0 for nu in F} (F: lists of moments), one vector per free monomial; returns (basis, free monomials)"""
    M = [[f[i] for i in range(j+1)] for f in F]; k = len(M)
    if k >= j+1:                     # U = 0: certify that j+1 of the functionals are independent on P_j
        if key not in FROZEN: FROZEN[key] = choose_cols([list(t) for t in zip(*M)], j+1)
        sel = FROZEN[key]; solve([M[i] for i in sel], [[ONE if l == i else ZERO for l in range(j+1)] for i in range(j+1)]); return [], []
    if k == 0: return [[ONE if i == q else ZERO for i in range(j+1)] for q in range(j+1)], list(range(j+1))
    if key not in FROZEN: FROZEN[key] = choose_cols(M, k)
    piv = FROZEN[key]; free = [i for i in range(j+1) if i not in piv]
    X = solve([[r[i] for i in piv] for r in M], [[-r[q] for q in free] for r in M]); out = []
    for l, q in enumerate(free):
        p = [ZERO]*(j+1); p[q] = ONE
        for t, i in enumerate(piv): p[i] = X[t][l]
        out.append(p)
    return out, free
def apJ(f, p): return dot([f[i+1]*Fr(1, i+1) for i in range(len(p))], p)      # f(J p)
def apS(f, y, p): return dot([f[i+1]-y*f[i] for i in range(len(p))], p)        # f((s-y) p)
def ap(f, p): return dot(f[:len(p)], p)
# ---------------------------------------------------------------- data
SD = json.load(open(SECF)); FX = json.load(open(FIXF)); MK = json.load(open(MKF)); OP = json.load(open(OPF))
e, I_ = SD['e'], SD['I']; ORD = [s[0] for s in SD['stages']]; NST = len(ORD); NG = SD['K']+2-I_
names = ['d', 'a']+['x%d' % (i+1) for i in range(I_)]
for k, o in enumerate(ORD): names += ['y%d' % (k+1)]+['f%d[%d]' % (k+1, i) for i in range(o+1)]
assert names == FX['names'], 'coordinate layout differs from cert2.py'
RAT = [ball(m, r) for m, r in MK['ratios']]; assert len(RAT) == NG-2
log('order %d: %d new stages, orders %s; e = %d, I = %d, %d marks; mark ratios known to radius %s' % (SD['K']+e+3, NST, ORD, e, I_, NG, max(t.rad() for t in RAT).str(3, radius=False)))
# the field element k: the real root near 0.1493 of 216k^5-738k^4+723k^3+72k^2-346k+48, enclosed by a certified sign change
quint = [48, -346, 72, 723, -738, 216]
roots = [r for r, mlt in fmpz_poly(quint).complex_roots() if abs(float(r.real.mid().str(20, radius=False))-0.1493) < 1e-3]; assert len(roots) == 1
lo, hi = Fr(roots[0].real.mid().str(800, radius=False))-Fr(1, 10**590), Fr(roots[0].real.mid().str(800, radius=False))+Fr(1, 10**590)
pv = lambda t: sum(Fr(c)*t**i for i, c in enumerate(quint)); assert pv(lo)*pv(hi) < 0
K = Q((lo+hi)/2)+arb(0, Q((hi-lo)/2))
def qk(l): return sum((Q(Fr(c))*K**i for i, c in enumerate(l)), arb(0))
DISC = qk(OP['disc'][0]); assert not OP['disc'][1]; SQ = DISC.sqrt(); assert DISC > 0
def el(t): return qk(t[0])+SQ*qk(t[1])
orows = [(o, [el(t) for t in f], [el(t) for t in r]) for o, f, r in OP['rows']]
oA = [[el(t) for t in r][:i] for i, r in enumerate(OP['A'])]; oc = [el(t) for t in OP['c']]; oz = [el(t) for t in OP['z']]
# independent subset of the opening rows of order >= j (own rule: greedy in the order of the file, midpoint rank test)
EXPECT = {7: 2, 8: 5, 9: 8}
def subset(j):
    use = [r for r in orows if r[0] >= j]; chosen = []; B = []
    for r in use:
        v = [midf(x) for x in r[1][:j+1]]
        for b, piv in B: f = v[piv]; v = [x-f*y for x, y in zip(v, b)]
        piv = max(range(j+1), key=lambda i: abs(v[i]))
        if abs(v[piv]) > 1e-12*max(1, max(abs(x) for x in r[1][:j+1])): B.append(([x/v[piv] for x in v], piv)); chosen.append(r)
    dimU = j+1-len(chosen)
    if j in EXPECT: assert dimU == EXPECT[j], (j, dimU)
    else: assert dimU == j, (j, dimU)                                  # j >= 10: only E_0
    return chosen
OSUB = {j: subset(j) for j in range(7, e+3)}
log('opening: %d rows; independent subsets of the rows of order >= j: sizes %s (dim U(7), U(8), U(9) = 2, 5, 8 as in exact_opening.py)' % (len(orows), {j: len(v) for j, v in OSUB.items()}))
# ---------------------------------------------------------------- the system
def unpack(v):
    d, a = v[0], v[1]; xs = v[2:2+I_]; k = 2+I_; st = []
    for o in ORD: st.append((v[k], v[k+1:k+2+o])); k += o+2
    assert k == len(v); return d, a, xs, st
RATIOS = list(RAT)
def psis(d, a, xs):
    marks = [ZERO, a]+[a*D(t) for t in RATIOS]; w = [ONE]
    for m in marks:                                       # w <- w * ((1-m) - t)
        w = [(w[i] if i < len(w) else ZERO)*(1-m)-(w[i-1] if i >= 1 else ZERO) for i in range(len(w)+1)]
    N = e+I_+4; di = ONE/d; f = []; pw = ONE
    for i in range(N): f.append(dot(w, [cv(Fr(1, i+j+1)) for j in range(len(w))])*pw); pw = pw*di
    out = [f]
    for x in reversed(xs): f = [f[i+1]-x*f[i] for i in range(len(f)-1)]; out.insert(0, f)
    return out
OSUBD = {j: [[D(x) for x in r[1]] for r in v] for j, v in OSUB.items()}
def Lfun(st, k, j): return OSUBD[j]+[st[l][1] for l in range(k) if ORD[l] >= j]
DROPS = {}; PERTURB = [False]
def system(v, info=None):
    d, a, xs, st = unpack(v); eq = []
    for k, o in enumerate(ORD):
        y, f = st[k]; P, free = kernel(Lfun(st, k, o-1), o-1, ('U', k))
        eJ = [apJ(f, p) for p in P]; eS = [apS(f, y, p) for p in P]
        if o-2 >= 7 and CONTROL != 'nolemmaD':
            G, _ = kernel(Lfun(st, k, o-2), o-2, ('G', k)); m = len(G)
            if m:
                Jg = [[ZERO]+[g[i]*Fr(1, i+1) for i in range(len(g))] for g in G]      # J g in P_(o-1)
                if k not in DROPS:
                    C = [[q[i] for i in free] for q in Jg]; DROPS[k] = [free[i] for i in choose_cols(C, m)]
                eS = [t for t, q in zip(eS, free) if q not in DROPS[k]]
        if info is not None: info.append((k+1, o, len(P), len(eJ)+len(eS)))
        eq += eJ+eS
    ps = psis(d, a, xs); L = Lfun(st, NST, e); P, _ = kernel(L, e, ('C', 0)); eq += [ap(ps[0], p) for p in P]+[apJ(ps[1], p) for p in P]
    if info is not None: info.append(('chain 0,1', e, len(P), 2*len(P)))
    for i in range(2, I_+1):
        L = L+[ps[i-1][:e+1]]
        if len(L) == e+1: break
        P, _ = kernel(L, e, ('C', i)); eq += [apJ(ps[i], p) for p in P]
        if info is not None: info.append(('chain %d' % i, e+1, len(P), len(P)))
    if CONTROL.startswith('eq:') and PERTURB[0]: q = int(CONTROL[3:])-1; eq[q] = eq[q]+Q(Fr(1, 10**40))      # only after Newton
    return eq
# ---------------------------------------------------------------- slice
V0 = [Q(Fr(s)) for s in FX['V0']]; ZC = [ball(m, r) for m, r in FX['Z']]
info = []; f0 = system([D(t) for t in V0], info); NEQ = len(f0)
log('equations %d; Lemma D left out (new stage: monomials) %s; max|F| at the start point of cert2.py %s' % (NEQ, {k+1: v for k, v in DROPS.items()}, max(abs(midf(t)) for t in f0)))
for t in info: print('     stage %-10s order %2s  dim U %2d  equations %2d' % t)
if MODE == 'theirs':
    act = list(FX['active']); base = list(V0)
else:
    import mpmath
    mpmath.mp.dps = 100; base = [Q(Fr(mpmath.nstr(mpmath.mpf(m), 60, strip_zeros=False))) for m, r in FX['Z']]
    NV = len(names); vv = [D(t, arb_mat(1, NV)) for t in [Q(Fr(m)) for m, r in FX['Z']]]
    for i, t in enumerate(vv): t.g[0, i] = arb(1)
    Jf = system(vv); Jm = [[mpmath.mpf(t.g[0, j].mid().str(110, radius=False)) for j in range(NV)] for t in Jf]
    Jm = [[x/mpmath.sqrt(mpmath.fsum(y*y for y in r)) for x in r] for r in Jm]; rows = list(range(NEQ)); cols = list(range(NV)); act = []; pivs = []
    for _ in range(NEQ):
        i, j = max(((i, j) for i in rows for j in cols), key=lambda t: abs(Jm[t[0]][t[1]])); act.append(j); pivs.append(abs(Jm[i][j])); rows.remove(i); cols.remove(j)
        for r in rows:
            fct = Jm[r][j]/Jm[i][j]
            if fct: Jm[r] = [x-fct*y for x, y in zip(Jm[r], Jm[i])]
    act = sorted(act); log('own slice by complete pivoting (100 digits): pivots %s .. %s; largest remaining entry %s' % (mpmath.nstr(pivs[0], 3), mpmath.nstr(pivs[-1], 3), mpmath.nstr(max(abs(Jm[i][j]) for i in rows for j in cols) if rows else 0, 3)))
    same = sorted(set(act) & set(FX['active'])); log('   %d of the %d active coordinates are also active in cert2.py; fixed here (%d): %s' % (len(same), len(act), len(names)-len(act), ' '.join(names[i] for i in range(len(names)) if i not in act)))
NV = len(act); assert NV == NEQ, (NV, NEQ)
def full(w): z = list(base); [z.__setitem__(i, t) for i, t in zip(act, w)]; return z
def F(w, grad):
    if grad:
        vs = [D(t, arb_mat(1, NV)) for t in w]
        for i, t in enumerate(vs): t.g[0, i] = arb(1)
    else: vs = [D(t) for t in w]
    zz = [D(t) for t in base]
    for i, t in zip(act, vs): zz[i] = t
    return system(zz)
def jacobian(w):
    f = F(w, True); Jm = arb_mat(NEQ, NV)
    for i, t in enumerate(f):
        if t.g is not None:
            for j in range(NV): Jm[i, j] = t.g[0, j]
    return [t.v for t in f], Jm
# ---------------------------------------------------------------- Newton (marks at midpoints), Krawczyk (marks as balls)
w = [base[i] if MODE == 'own' else Q(Fr(FX['Z'][i][0])) for i in act]
RATIOS[:] = [t.mid() for t in RAT]
for it in range(7):
    fv, Jm = jacobian(w); fm = arb_mat(NEQ, 1, [t.mid() for t in fv]); dx = Jm.mid().solve(fm)
    w = [(w[i]-dx[i, 0]).mid() for i in range(NV)]
    log('Newton %d: max|F| %s  max|step| %s' % (it, max(t.mid().abs_upper() for t in fv).str(3, radius=False), max(dx[i, 0].mid().abs_upper() for i in range(NV)).str(3, radius=False)))
RATIOS[:] = RAT; PERTURB[0] = True
if CONTROL.startswith('mark:'): q = int(CONTROL[5:])-1; RATIOS[q] = RATIOS[q]+Q(Fr(1, 10**40))
if CONTROL == 'x0': w[7] = w[7]+Q(Fr(1, 10**40))
def krawczyk(x0, r):
    r = Q(Fr(r)); _, J0 = jacobian(x0); Y = J0.mid().inv().mid()
    fx = F(x0, False); f0 = arb_mat(NV, 1, [t.v for t in fx])
    X = [t+arb(0, r) for t in x0]; _, JX = jacobian(X)
    M = arb_mat(NV, NV);
    YJ = Y*JX
    for i in range(NV):
        for j in range(NV): M[i, j] = (1 if i == j else 0)-YJ[i, j]
    Kv = -(Y*f0)+M*arb_mat(NV, 1, [arb(0, r)]*NV)
    img = max(Kv[i, 0].abs_upper() for i in range(NV)); nrm = max(sum((M[i, j].abs_upper() for j in range(NV)), arb(0)) for i in range(NV))
    ok = all(Kv[i, 0].abs_upper() < r for i in range(NV))
    log('Krawczyk n=%d, radius %s: max|K - x0| <= %s, row norm of 1 - Y F\'(X) <= %s: %s' % (NV, r.str(3, radius=False), img.str(3, radius=False), nrm.str(3, radius=False), 'PASSED' if ok else 'FAILED'))
    if not ok: raise ArithmeticError('Krawczyk test failed')
    return [x0[i]+Kv[i, 0] for i in range(NV)]
for r in RADS: box = krawczyk(w, r)
if CONTROL: log('control %s: the test passed (this control should have been rejected)' % CONTROL); sys.exit(2)
Z = full(box)
res = {'mode': MODE, 'active': act, 'names': names, 'box': [[t.mid().str(700, radius=False), (t.rad()+abs(t.mid())*Q(Fr(1, 10**698))).str(5, radius=False)] for t in Z], 'note': 'radii include the rounding of the 700-digit midpoints'}
log('certified box: largest radius %s' % max(t.rad() for t in Z).str(3, radius=False))
if MODE == 'theirs':
    bad = [names[i] for i in range(len(names)) if 0 not in (Z[i]-ZC[i])]
    dist = max(abs(Z[i].mid()-ZC[i].mid()).abs_upper() for i in range(len(names)))
    log('comparison with the certified box of cert2.py: %d of %d coordinates overlap; largest distance of the midpoints %s' % (len(names)-len(bad), len(names), dist.str(3, radius=False)))
    assert not bad, bad
else:
    dist = max(abs(Z[i].mid()-ZC[i].mid()).abs_upper() for i in range(len(names))); log('distance of this zero from the zero of cert2.py (another point of the family): %s' % dist.str(3, radius=False))
# ---------------------------------------------------------------- on the box: Lemma D minors
d, a, xs, st = unpack([D(t) for t in Z])
for k in sorted(DROPS):
    o = ORD[k]; G, _ = kernel(Lfun(st, k, o-2), o-2, ('G', k)); P, free = kernel(Lfun(st, k, o-1), o-1, ('U', k))
    Jg = [[ZERO]+[g[i]*Fr(1, i+1) for i in range(len(g))] for g in G]; C = [[q[i] for i in DROPS[k]] for q in Jg]
    solve(C, [[ONE if i == l else ZERO for l in range(len(C))] for i in range(len(C))])
    # J g lies in U(o-1) at the zero (inclusion of Section 3): every functional of L(o-1) kills it (consistency, balls contain 0)
    incl = max(abs(ap(nu, q).v).abs_upper() for nu in Lfun(st, k, o-1) for q in Jg)
    log('Lemma D, new stage %d (order %d): %d equation(s) left out at monomials %s; minor regular%s; max |nu(J g)|, nu in L(%d): %s (all contain 0: %s)' % (k+1, o, len(C), DROPS[k], '' if len(C) > 1 else ' (value %s)' % C[0][0].v.str(6), o-1, incl.str(3, radius=False), all(0 in ap(nu, q).v for nu in Lfun(st, k, o-1) for q in Jg)))
# ---------------------------------------------------------------- the linear system of the second part (LOWER Lemma 1, own code)
A = [[D(x) for x in r]+[ZERO]*(len(oc)-len(r)) for r in oA]; c = [D(x) for x in oc]; z = [D(x) for x in oz]
rows = [(o, [D(x) for x in f], [D(x) for x in r]) for o, f, r in orows]
avail = {j: [(o, [D(x) for x in f], [D(x) for x in r]) for o, f, r in OSUB[j]] for j in range(7, e+3)}
worst = [arb(0)]; zmin = [None]; sep = [None]
def combo(R_, j, tg):
    M = [[r[1][i] for r in R_] for i in range(j+1)]; I = choose_cols([list(t) for t in zip(*M)], len(R_))
    W = solve([M[i] for i in I], [[tg[i]] for i in I]); W = [t[0] for t in W]
    for i in range(j+1):
        res = dot(W, M[i])-tg[i]
        if 0 not in res.v: raise ArithmeticError('combination inconsistent')
        worst[0] = max(worst[0], abs(res.v).abs_upper())
    n = len(c); return [dot(W, [r[2][s] if s < len(r[2]) else ZERO for r in R_]) for s in range(n)]
def add_stage(o, y, f, R_, mprime=None):
    n = len(c); g = combo(R_, o-1, [f[i+1]*Fr(1, i+1) for i in range(o)])
    if mprime is None: mprime = [-t for t in combo(R_, o-1, [f[i+1]-y*f[i] for i in range(o)])]
    m = [mprime[s]/(c[s]-y) for s in range(n)]
    for s in range(n):
        dd = abs((c[s]-y).v).abs_lower(); sep[0] = dd if sep[0] is None or dd < sep[0] else sep[0]
    row = [g[i]+dot(m[i+1:], [A[l][i] for l in range(i+1, n)]) for i in range(n)]
    zs = f[0]+dot(m, z); A.append(row); c.append(y); z.append(zs)
    azcz = dot(row, z[:n])-y*zs; assert 0 in azcz.v, 'A z = C z fails'
    for r in A: r.extend([ZERO]*(n+1-len(r)))
    return (o, f, [-t for t in m]+[ONE])
def pad(r): return list(r)+[ZERO]*(len(c)-len(r))
newrows = []
for k, o in enumerate(ORD):
    y, f = st[k]; R_ = [(oo, ff, pad(rr)) for oo, ff, rr in avail[o-1]]; new = add_stage(o, y, f, R_); newrows.append(new)
    for j in avail:
        if j <= o: avail[j].append(new)
ps = psis(d, a, xs); Te = [(oo, ff, pad(rr)) for oo, ff, rr in avail[e]]; assert len(Te) == 7
rho = combo(Te, e, ps[0][:e+1]); chain = []
for i in range(1, I_+1):
    R_ = [(oo, ff, pad(rr)) for oo, ff, rr in Te[:e+1]]; new = add_stage(e+1, xs[i-1], ps[i][:e+2], R_, mprime=[-t for t in pad(rho)])
    Te.append(new); chain.append(new); rho = new[2]
n2 = len(c); rho = pad(rho)
H = [combo([(oo, ff, pad(rr)) for oo, ff, rr in Te[:e+1]], e, [ONE if i == l else ZERO for i in range(e+1)]) for l in range(e+1)]
log('second part: %d stages; the e+1 = %d rows of order >= %d are independent on P_%d (certified solves); all overdetermined combinations consistent (all contain 0, |.| <= %s)' % (n2, e+1, e, e, worst[0].str(3, radius=False)))
log('   every new node differs from every earlier node (all divisions certified); smallest |c_s - y|: %s; smallest |z| of a new stage %s' % (sep[0].str(3, radius=False), min(abs(t.v).abs_lower() for t in z[15:]).str(3, radius=False)))
marks = [ZERO, a]+[a*D(t) for t in RATIOS]; X2 = [1-d*t for t in c]
for t in rho: nz(t.v)
for t in X2:
    for m in marks: nz((t-m).v)
for i in range(NG):
    for j in range(i): nz((marks[i]-marks[j]).v)
log('   (H3): all %d entries of rho nonzero (smallest %s); no physical node 1 - d c_s equals a mark (smallest distance %s); marks distinct (%s)' % (n2, min(abs(t.v).abs_lower() for t in rho).str(3, radius=False), min(abs((t-m).v).abs_lower() for t in X2 for m in marks).str(3, radius=False), min(abs((marks[i]-marks[j]).v).abs_lower() for i in range(NG) for j in range(i)).str(3, radius=False)))
# words: v = w(A, C) z, polynomial coef * t^len
ctx.prec = BITS
Am = arb_mat(n2, n2); Cm = arb_mat(n2, n2)
for i in range(n2):
    Cm[i, i] = c[i].v
    for j in range(n2): Am[i, j] = A[i][j].v
layer = [(arb_mat(n2, 1, [t.v for t in z]), Fr(1))]; checks = []
for o, f, r in newrows+chain: checks.append(('row', o, [t.v for t in f], arb_mat(1, n2, [t.v for t in pad(r)])))
rc = [t.v for t in rho]; psiI = [t.v for t in ps[I_]]
for i in range(I_+1):
    vec = arb_mat(1, n2, [rc[s]*c[s].v**i for s in range(n2)]); checks.append(('rho C^%d' % i, e+1 if i <= I_-1 else e, psiI[i:], vec))
worst_w = {}; ctrl = arb(0)
for L in range(0, e+2):
    for name, o, fun, vec in checks:
        if L <= o or (name == 'rho C^%d' % I_ and L == e+1):
            for v, co in layer:
                dv = (vec*v)[0, 0]-Q(co)*fun[L]
                if L <= o:
                    if 0 not in dv: raise ArithmeticError('word of length %d fails for %s' % (L, name))
                    worst_w[name] = max(worst_w.get(name, arb(0)), abs(dv).abs_upper())
                else: ctrl = max(ctrl, abs(dv).abs_lower())
    if L == e+1: break
    layer = [t for v, co in layer for t in ((Am*v, co/(L+1)), (Cm*v, co))]
log('[I, consistency] all %d words of length <= 13 (<= order): every new row, chain row and rho C^i ((H1), (H2)) gives its functional; all balls contain 0; largest |defect| %s' % (2**(e+2)-1, max(worst_w.values()).str(3, radius=False)))
log('   control: rho C^%d on words of length %d (order %d is needed only for i <= %d): largest lower bound of |defect| %s (> 0: some word certainly fails, as it should)' % (I_, e+1, e+1, I_-1, ctrl.str(3, radius=False)))
json.dump(res, open(OUTF, 'w')); log('written', OUTF)
