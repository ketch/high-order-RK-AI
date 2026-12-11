"""Independent certificate of the second part of the order-29 method with 94 stages (checker B of realization/certify29, 2026-12-11).

Own program. It shares no code with realization/certify29/cert2.py, ballc.py/ballc.c or checks/certify28_b/own2.py. Ball arithmetic:
python-flint (arb, arb_mat). Derivatives: own forward mode (class V: value and gradient row). Krawczyk test: own implementation.

FORMULATION ("fit weights as unknowns"; differs from cert2.py, which eliminates the weights on frozen square minors, and from own2.py,
which writes the equations on frozen kernel bases). Notation of realization/certify28/NOTES.md, Section 1.
  * Stage k of order o, node y, functional f (moments f[0..o]); L = L(o-1) = the opening functionals of order >= o-1 (an independent
    subset, chosen here) and the functionals of the earlier new stages of order >= o-1. Unknowns WJ, WS (one per functional in L).
      (A_J)  f[i+1]/(i+1)    - sum_l WJ_l nu_l[i] = 0,  i = 0..o-1       (f J = sum WJ_l nu_l on P_(o-1))
      (A_s)  f[i+1] - y f[i] - sum_l WS_l nu_l[i] = 0,  i = 0..o-1       (f((s-y).) = sum WS_l nu_l on P_(o-1))
    Lemma D (o-2 >= 7, m = dim U(o-2) > 0): the (A_s) equations at m monomials S are left out, S chosen here by complete pivoting on
    the coefficients of J g_l (g_l a basis of U(o-2)); then sum_i (J g_l)_i (A_s)_i = f((s-y)J g_l) - sum WS nu(J g_l) = 0 on the
    zero set of the other equations, so the left-out ones follow when the m x m minor at S is regular (certified on the box).
  * chain: psi_I(p) = int_0^1 prod_marks (1-t-m) p(t/d) dt, psi_(i-1) = psi_i((s-x_i) .);
      psi_0 = sum W0 nu on P_e (nu in L(e));  psi_1 J = sum W1 nu on P_e;  psi_i J = sum Wi (L(e), psi_1..psi_(i-1)) on P_e for
      i = 2.. while that list has fewer than e+1 members.
  * unknowns: the active coordinates of cert2.py's slice (names and exact fixed values read from the author's box.json) and all weights.
After the Krawczyk test (marks as balls), on the certified box, all in ball arithmetic and own code: overlap with the author's box;
Lemma-D minors; consistency of the left-out equations and of the inclusion J g in U(o-1); the linear system of the second part built
by LOWER Lemma 1 directly from the certified weights (every division certified); chain rows; the front e (e+1 independent functionals
of order >= e on P_e); (H3); and all words of length <= order for every row ((H1), (H2) for rho C^i), with a control.

usage: python3 -B own29.py SECOND.json OPENING.json MARKS.json AUTHOR_BOX.json BITS RADIUS[,RADIUS2] OUT.json [control=eq:K|mark:K|x0]
"""
import sys, json, time
from fractions import Fraction as Fr
from flint import arb, arb_mat, fmpq, fmpz_poly, ctx
T0 = time.time()
def log(*a): print('[%6.0f s]' % (time.time()-T0), *a, flush=True)
SECF, OPF, MKF, BOXF, BITS, RADS, OUTF = sys.argv[1:8]; CONTROL = sys.argv[8][8:] if len(sys.argv) > 8 else ''
BITS = int(BITS); ctx.prec = BITS; RADS = RADS.split(',')
def Q(x):
    """ball containing the exact rational x (arb_set_fmpq keeps the rounding error)"""
    x = Fr(x); return arb(fmpq(x.numerator, x.denominator))
def dec(m, r):
    """ball containing every number within r of the decimal m"""
    return Q(m)+arb(0, Q(r)*Q(Fr(10001, 10000)))
def nz(x, what='ball contains 0'):
    if 0 in x: raise ArithmeticError(what)
    return x
def fm(x): return float(x.mid().str(25, radius=False))
# ------------------------------------------------------------------ forward-mode values (gradient: 1 x NV arb_mat or None)
NV = [0]
class V:
    __slots__ = ('v', 'g')
    def __init__(s, v, g=None): s.v = v; s.g = g
    def __add__(s, o):
        o = lift(o)
        if s.g is None: g = o.g
        elif o.g is None: g = s.g
        else: g = s.g+o.g
        return V(s.v+o.v, g)
    __radd__ = __add__
    def __neg__(s): return V(-s.v, None if s.g is None else -s.g)
    def __sub__(s, o): return s+(-lift(o))
    def __rsub__(s, o): return lift(o)+(-s)
    def __mul__(s, o):
        o = lift(o)
        if s.g is None: g = None if o.g is None else o.g*s.v
        elif o.g is None: g = s.g*o.v
        else: g = s.g*o.v+o.g*s.v
        return V(s.v*o.v, g)
    __rmul__ = __mul__
    def __truediv__(s, o):
        o = lift(o); nz(o.v, 'division by a ball containing 0'); q = s.v/o.v
        if o.g is None: g = None if s.g is None else s.g*(1/o.v)
        elif s.g is None: g = o.g*(-q/o.v)
        else: g = (s.g-o.g*q)*(1/o.v)
        return V(q, g)
    def __rtruediv__(s, o): return lift(o)/s
def lift(x):
    if isinstance(x, V): return x
    if isinstance(x, arb): return V(x)
    return V(Q(x))
ZERO, ONE = lift(0), lift(1)
def vsum(it):
    s = ZERO
    for t in it: s = s+t
    return s
def gj_solve(M, B):
    """M X = B, M square (lists of V); Gauss-Jordan in balls; pivot = largest lower bound; fails if all candidates contain 0"""
    n = len(M); T = [list(M[i])+list(B[i]) for i in range(n)]
    for c in range(n):
        p = max(range(c, n), key=lambda i: T[i][c].v.abs_lower()); nz(T[p][c].v, 'singular matrix'); T[c], T[p] = T[p], T[c]
        inv = ONE/T[c][c]; T[c] = [x*inv for x in T[c]]
        for i in range(n):
            if i != c and not (T[i][c].g is None and T[i][c].v == 0): f = T[i][c]; T[i] = [x-f*y for x, y in zip(T[i], T[c])]
    return [r[n:] for r in T]
def pivots_complete(M, k):
    """k (row, column) pivots of the matrix M (floats) by complete pivoting; returns the columns"""
    A = [list(r) for r in M]; rows = list(range(len(A))); cols = list(range(len(A[0]))); out = []
    for _ in range(k):
        i, j = max(((i, j) for i in rows for j in cols), key=lambda t: abs(A[t[0]][t[1]])); assert A[i][j] != 0
        out.append(j); rows.remove(i); cols.remove(j)
        for r in rows:
            f = A[r][j]/A[i][j]; A[r] = [x-f*y for x, y in zip(A[r], A[i])]
    return sorted(out)
# ------------------------------------------------------------------ data
SD = json.load(open(SECF)); OP = json.load(open(OPF)); MK = json.load(open(MKF)); BX = json.load(open(BOXF))
e, I_, KD = SD['e'], SD['I'], SD['K']; ORD = [s[0] for s in SD['stages']]; NST = len(ORD); NG = KD+2-I_; P_ = KD+e+3
names = ['d', 'a']+['x%d' % (i+1) for i in range(I_)]
for k, o in enumerate(ORD): names += ['y%d' % (k+1)]+['f%d[%d]' % (k+1, i) for i in range(o+1)]
assert names == BX['names'], 'coordinate layout differs from the author box'
RAT = [dec(m, r) for m, r in MK['ratios']]; assert len(RAT) == NG-2
log('order %d = K + e + 3 (K = %d, e = %d); %d new stages of orders %s; I = %d chain stages; %d marks; mark ratios: radius <= %s' % (P_, KD, e, NST, ORD, I_, NG, max(t.rad() for t in RAT).str(3, radius=False)))
# k: the root in (0.149, 0.150) of 216k^5-738k^4+723k^3+72k^2-346k+48 (cgpt/priority-work/opening5.py), by a certified sign change
QUINT = [48, -346, 72, 723, -738, 216]
rr = [r for r, _ in fmpz_poly(QUINT).complex_roots() if 0.149 < fm(r.real) < 0.150 and abs(fm(r.imag)) < 1e-30]; assert len(rr) == 1
DG = int(BITS*0.30103); c0 = Fr(rr[0].real.mid().str(DG+20, radius=False)); lo, hi = c0-Fr(1, 10**(DG-12)), c0+Fr(1, 10**(DG-12))
pv = lambda t: sum(Fr(c)*t**i for i, c in enumerate(QUINT)); assert pv(lo)*pv(hi) < 0 and Fr(149, 1000) < lo < hi < Fr(150, 1000)
KK = Q((lo+hi)/2)+arb(0, Q((hi-lo)/2))
def qk(l): return sum((Q(Fr(c))*KK**i for i, c in enumerate(l)), arb(0))
assert not OP['disc'][1]; DISC = qk(OP['disc'][0]); nz(DISC); assert DISC > 0; SQ = DISC.sqrt()
def el(t): return qk(t[0])+SQ*qk(t[1])
OROWS = [(o, [el(t) for t in f], [el(t) for t in r]) for o, f, r in OP['rows']]
OA = [[el(t) for t in r][:i] for i, r in enumerate(OP['A'])]; OC = [el(t) for t in OP['c']]; OZ = [el(t) for t in OP['z']]; N0 = len(OC)
log('opening: %d stages, %d rows of orders %s; swap = %s' % (N0, len(OROWS), [o for o, f, r in OROWS], OP.get('swap')))
# independent subset of the opening rows of order >= j (own rule: Gram-Schmidt on midpoints, rows taken from the LAST one backwards)
EXPECT = {7: 2, 8: 5, 9: 8}
def osub(j):
    import mpmath
    mpmath.mp.dps = 60; use = [r for r in reversed(OROWS) if r[0] >= j]; basis = []; out = []
    for r in use:
        v = [mpmath.mpf(x.mid().str(70, radius=False)) for x in r[1][:j+1]]; n0 = mpmath.sqrt(mpmath.fsum(t*t for t in v))
        for b in basis: s = mpmath.fsum(p*q for p, q in zip(v, b)); v = [p-s*q for p, q in zip(v, b)]
        n1 = mpmath.sqrt(mpmath.fsum(t*t for t in v))
        if n1 > mpmath.mpf(10)**-30*n0: basis.append([t/n1 for t in v]); out.append(r)
    dimU = j+1-len(out); assert dimU == EXPECT.get(j, j), (j, dimU)
    return out
OSUB = {j: osub(j) for j in range(7, e+3)}
log('independent subsets of the opening rows of order >= j: sizes %s (dim U(7), U(8), U(9) = 2, 5, 8; U(j) = s P_(j-1) for j >= 10)' % {j: len(v) for j, v in OSUB.items()})
# ------------------------------------------------------------------ unknowns
NAMEIDX = {n: i for i, n in enumerate(names)}
ACT = [NAMEIDX[n] for n in BX['active']]; assert len(set(ACT)) == len(ACT)
FIXED = {NAMEIDX[n]: Q(Fr(s)) for n, s in BX['fixed'].items()}; assert len(FIXED)+len(ACT) == len(names) and not set(FIXED) & set(ACT)
def Lsizes(k, j): return len(OSUB[j])+sum(1 for l in range(k) if ORD[l] >= j)
WL = []                                                         # (label, count) of the weight blocks
for k, o in enumerate(ORD): WL += [('WJ%d' % (k+1), Lsizes(k, o-1)), ('WS%d' % (k+1), Lsizes(k, o-1))]
nLe = Lsizes(NST, e); WL += [('W0', nLe), ('W1', nLe)]
for i in range(2, I_+1):
    if nLe+i-1 == e+1: break
    WL.append(('W%d' % i, nLe+i-1))
NW = sum(c for _, c in WL); NU = len(ACT)+NW
log('unknowns: %d active coordinates (the slice of cert2.py: %d fixed at the exact decimals of the author box) + %d fit weights = %d' % (len(ACT), len(FIXED), NW, NU))
RATIOS = list(RAT)
def unpack(u):
    """u: list of V (length NU) -> coordinates (all names) and weight blocks"""
    z = [None]*len(names)
    for i, t in FIXED.items(): z[i] = V(t)
    for i, t in zip(ACT, u): z[i] = t
    W = {}; p = len(ACT)
    for lab, c in WL: W[lab] = u[p:p+c]; p += c
    d, a = z[0], z[1]; xs = z[2:2+I_]; st = []; q = 2+I_
    for o in ORD: st.append((z[q], z[q+1:q+2+o])); q += o+2
    return z, d, a, xs, st, W
def psis(d, a, xs):
    marks = [ZERO, a]+[a*V(t) for t in RATIOS]; w = [ONE]
    for m in marks:                                   # w(t) <- w(t) ((1-m) - t)
        w = [(w[i] if i < len(w) else ZERO)*(1-m)-(w[i-1] if i >= 1 else ZERO) for i in range(len(w)+1)]
    N = e+I_+4; dinv = ONE/d; f = []; pw = ONE
    for k in range(N): f.append(vsum(c*Q(Fr(1, k+j+1)) for j, c in enumerate(w))*pw); pw = pw*dinv
    out = [f]
    for x in reversed(xs): f = [f[i+1]-x*f[i] for i in range(len(f)-1)]; out.insert(0, f)
    return out
OSV = {j: [[V(x) for x in r[1]] for r in v] for j, v in OSUB.items()}
def Lfun(st, k, j): return OSV[j]+[st[l][1] for l in range(k) if ORD[l] >= j]
def fit(target, L, W, n): return [target[i]-vsum(w*nu[i] for w, nu in zip(W, L)) for i in range(n)]
def kernel_float(L, j):
    """basis of the annihilator of L on P_j at midpoints (mpmath 60 digits), for the choice of the Lemma-D monomials only"""
    import mpmath
    mpmath.mp.dps = 60; M = mpmath.matrix([[mpmath.mpf(nu[i].v.mid().str(70, radius=False)) for i in range(j+1)] for nu in L])
    U, S, Vt = mpmath.svd_r(M, full_matrices=True); r = len(L)
    return [[Vt[q, i] for i in range(j+1)] for q in range(r, j+1)]
DROP = {}; PERT = [None]
def system(u):
    z, d, a, xs, st, W = unpack(u); eq = []
    for k, o in enumerate(ORD):
        y, f = st[k]; L = Lfun(st, k, o-1)
        eJ = fit([f[i+1]*Q(Fr(1, i+1)) for i in range(o)], L, W['WJ%d' % (k+1)], o)
        eS = fit([f[i+1]-y*f[i] for i in range(o)], L, W['WS%d' % (k+1)], o)
        if o-2 >= 7:
            m = (o-1)-len(Lfun(st, k, o-2))
            if m > 0:
                if k not in DROP:
                    G = kernel_float(Lfun(st, k, o-2), o-2); assert len(G) == m
                    Jg = [[0.0]+[float(g[i])/(i+1) for i in range(len(g))] for g in G]       # J g in P_(o-1)
                    DROP[k] = pivots_complete(Jg, m)
                eS = [t for i, t in enumerate(eS) if i not in DROP[k]]
        eq += eJ+eS
    ps = psis(d, a, xs); L = Lfun(st, NST, e)
    eq += fit(ps[0][:e+1], L, W['W0'], e+1)+fit([ps[1][i+1]*Q(Fr(1, i+1)) for i in range(e+1)], L, W['W1'], e+1)
    for i in range(2, I_+1):
        L = L+[ps[i-1]]
        if len(L) == e+1: break
        eq += fit([ps[i][q+1]*Q(Fr(1, q+1)) for q in range(e+1)], L, W['W%d' % i], e+1)
    if PERT[0] is not None: eq[PERT[0]] = eq[PERT[0]]+Q(Fr(1, 10**40))
    return eq
def F(w, grad):
    if grad:
        u = []
        for i, t in enumerate(w): g = arb_mat(1, NU); g[0, i] = arb(1); u.append(V(t, g))
    else: u = [V(t) for t in w]
    return system(u)
def jac(w):
    f = F(w, True); M = arb_mat(len(f), NU)
    for i, t in enumerate(f):
        if t.g is not None:
            for j in range(NU): M[i, j] = t.g[0, j]
    return [t.v for t in f], M
# ------------------------------------------------------------------ start: author's midpoints, weights by least squares
AB = [dec(m, r) for m, r in BX['box']]
w0 = [Q(Fr(BX['box'][i][0])) for i in ACT]
RATIOS[:] = [t.mid() for t in RAT]
def start_weights(w_act):
    u = [V(t) for t in w_act]+[ZERO]*NW; z, d, a, xs, st, W = unpack(u); out = []
    def ls(target, L, n):
        A = arb_mat(n, len(L), [L[l][i].v.mid() for i in range(n) for l in range(len(L))]); b = arb_mat(n, 1, [t.v.mid() for t in target])
        x = (A.transpose()*A).mid().solve((A.transpose()*b).mid()); return [x[i, 0].mid() for i in range(len(L))]
    ps = psis(d, a, xs)
    for k, o in enumerate(ORD):
        y, f = st[k]; L = Lfun(st, k, o-1)
        out += ls([f[i+1]*Q(Fr(1, i+1)) for i in range(o)], L, o)+ls([f[i+1]-y*f[i] for i in range(o)], L, o)
    L = Lfun(st, NST, e); out += ls(ps[0][:e+1], L, e+1)+ls([ps[1][i+1]*Q(Fr(1, i+1)) for i in range(e+1)], L, e+1)
    for i in range(2, I_+1):
        L = L+[ps[i-1]]
        if len(L) == e+1: break
        out += ls([ps[i][q+1]*Q(Fr(1, q+1)) for q in range(e+1)], L, e+1)
    return out
w = w0+start_weights(w0)
f0 = F(w, False); NEQ = len(f0)
log('equations %d (square: %s); Lemma D left out (new stage: monomials) %s; max|F| at the start %s' % (NEQ, NEQ == NU, {k+1: v for k, v in sorted(DROP.items())}, max(abs(t.v.mid()) for t in f0).str(3, radius=False)))
assert NEQ == NU
for it in range(4):
    fv, Jm = jac(w); dx = Jm.mid().solve(arb_mat(NEQ, 1, [t.mid() for t in fv]), algorithm='approx')
    w = [(w[i]-dx[i, 0]).mid() for i in range(NU)]
    log('Newton %d: max|F| %s, max|step| %s' % (it, max(t.mid().abs_upper() for t in fv).str(3, radius=False), max(dx[i, 0].mid().abs_upper() for i in range(NU)).str(3, radius=False)))
log('distance of the Newton zero from the author midpoints (active coordinates): %s' % max(abs(w[q]-w0[q]).abs_upper() for q in range(len(ACT))).str(3, radius=False))
# ------------------------------------------------------------------ Krawczyk with the marks as balls
RATIOS[:] = RAT
if CONTROL.startswith('eq:'): PERT[0] = int(CONTROL[3:])-1
if CONTROL.startswith('mark:'): q = int(CONTROL[5:])-1; RATIOS[q] = RATIOS[q]+Q(Fr(1, 10**40))
if CONTROL == 'x0': w[5] = w[5]+Q(Fr(1, 10**40))
def krawczyk(x0, r):
    r = Q(Fr(r)); fx = F(x0, False); f0 = arb_mat(NU, 1, [t.v for t in fx])
    _, J0 = jac(x0); Y = J0.mid().solve(arb_mat(NU, NU, [arb(int(i == j)) for i in range(NU) for j in range(NU)]), algorithm='approx').mid()
    X = [t+arb(0, r) for t in x0]; _, JX = jac(X)
    M = arb_mat(NU, NU)
    YJ = Y*JX
    for i in range(NU):
        for j in range(NU): M[i, j] = (1 if i == j else 0)-YJ[i, j]
    Kv = -(Y*f0)+M*arb_mat(NU, 1, [arb(0, r)]*NU)
    img = max(Kv[i, 0].abs_upper() for i in range(NU)); nrm = max(sum((M[i, j].abs_upper() for j in range(NU)), arb(0)) for i in range(NU))
    ok = all(Kv[i, 0].abs_upper() < r for i in range(NU))
    log('Krawczyk, n = %d, box radius %s: max|K(X) - x0| <= %s, row norm of 1 - Y F\'(X) <= %s: %s' % (NU, r.str(3, radius=False), img.str(3, radius=False), nrm.str(3, radius=False), 'PASSED' if ok else 'FAILED'))
    if not ok: raise ArithmeticError('Krawczyk test failed')
    return [x0[i]+Kv[i, 0] for i in range(NU)]
try:
    for r in RADS: box = krawczyk(w, r)
except ArithmeticError as x:
    log('REJECTED:', x); sys.exit(3 if CONTROL else 1)
if CONTROL: log('control %s: the test PASSED (it should have been rejected)' % CONTROL); sys.exit(2)
log('certified: a unique zero of the %d x %d system in the box, for every value of the mark ratios in their balls' % (NU, NU))
# ------------------------------------------------------------------ on the box
u = [V(t) for t in box]; z, d, a, xs, st, W = unpack(u)
bad = [names[i] for i in ACT if 0 not in (z[i].v-AB[i])]
log('overlap with the author box (%s): %d of %d active coordinates overlap; largest distance of the midpoints %s; largest radius here %s' % (BOXF.split('/')[-2] + '/' + BOXF.split('/')[-1], len(ACT)-len(bad), len(ACT), max(abs(z[i].v.mid()-AB[i].mid()).abs_upper() for i in ACT).str(3, radius=False), max(z[i].v.rad() for i in ACT).str(3, radius=False)))
assert not bad, bad
def kernel_ball(L, j, key, _piv={}):
    """basis of the annihilator of L on P_j in balls: pivot monomials by complete pivoting on midpoints, then a certified solve"""
    M = [[nu[i] for i in range(j+1)] for nu in L]
    if key not in _piv: _piv[key] = pivots_complete([[fm(x.v) for x in r] for r in M], len(L))
    piv = _piv[key]; free = [i for i in range(j+1) if i not in piv]
    X = gj_solve([[r[i] for i in piv] for r in M], [[-r[q] for q in free] for r in M]); out = []
    for l, q in enumerate(free):
        p = [ZERO]*(j+1); p[q] = ONE
        for t, i in enumerate(piv): p[i] = X[t][l]
        out.append(p)
    return out
worstD = arb(0)
for k in sorted(DROP):
    o = ORD[k]; y, f = st[k]; G = kernel_ball(Lfun(st, k, o-2), o-2, k); Jg = [[ZERO]+[g[i]*Q(Fr(1, i+1)) for i in range(len(g))] for g in G]
    C = [[q[i] for i in DROP[k]] for q in Jg]; gj_solve(C, [[ONE if i == l else ZERO for l in range(len(C))] for i in range(len(C))])
    L1 = Lfun(st, k, o-1); incl = [vsum(nu[i]*q[i] for i in range(o)) for nu in L1 for q in Jg]
    eS = fit([f[i+1]-y*f[i] for i in range(o)], L1, W['WS%d' % (k+1)], o); left = [eS[i] for i in DROP[k]]
    assert all(0 in t.v for t in incl+left); worstD = max([worstD]+[abs(t.v).abs_upper() for t in incl+left])
    log('   Lemma D, new stage %2d (order %2d): left out (A_s) at monomials %s; minor of the J g coefficients regular%s' % (k+1, o, DROP[k], ' (value %s)' % C[0][0].v.str(6, radius=False) if len(C) == 1 else ' (%d x %d)' % (len(C), len(C))))
log('   on the box: the left-out equations and nu(J g), nu in L(o-1), g in U(o-2), all contain 0 (largest %s)' % worstD.str(3, radius=False))
# ------------------------------------------------------------------ the linear system (LOWER Lemma 1) from the certified weights
A = [[V(x) for x in r] for r in OA]; c = [V(x) for x in OC]; zt = [V(x) for x in OZ]
def pad(r, n): return list(r)+[ZERO]*(n-len(r))
rows = {}                                     # j -> list of (order, functional, row) of the available rows of order >= j
for j, v in OSUB.items(): rows[j] = [(o, [V(x) for x in f], [V(x) for x in r]) for o, f, r in v]
minsep = [None]; azcz = [arb(0)]
def add_stage(o, y, fun, R, WJ, mprime):
    """new stage by LOWER Lemma 1: g = sum WJ_l (row_l), m = m'/(c - y), A-row g + m A, zt = fun(1) + m zt, new row delta - m"""
    n = len(c); g = [vsum(wl*pad(r[2], n)[s] for wl, r in zip(WJ, R)) for s in range(n)]
    m = []
    for s in range(n):
        dd = c[s]-y; nz(dd.v, 'new node equals an earlier node'); m.append(mprime[s]/dd)
        lb = abs(dd.v).abs_lower(); minsep[0] = lb if minsep[0] is None or lb < minsep[0] else minsep[0]
    row = [g[i]+vsum(m[l]*A[l][i] for l in range(i+1, n)) for i in range(n)]
    zs = fun[0]+vsum(m[s]*zt[s] for s in range(n)); A.append(row); c.append(y); zt.append(zs)
    for r in A: r.extend([ZERO]*(n+1-len(r)))
    q = vsum(row[i]*zt[i] for i in range(n))-y*zs; assert 0 in q.v, 'A zt = C zt fails'; azcz[0] = max(azcz[0], abs(q.v).abs_upper())
    return (o, fun, [-t for t in m]+[ONE])
newrows = []
for k, o in enumerate(ORD):
    y, f = st[k]; R = rows[o-1]; n = len(c)
    assert len(R) == len(W['WJ%d' % (k+1)]) == len(Lfun(st, k, o-1))
    mprime = [-vsum(wl*pad(r[2], n)[s] for wl, r in zip(W['WS%d' % (k+1)], R)) for s in range(n)]
    new = add_stage(o, y, f, R, W['WJ%d' % (k+1)], mprime); newrows.append(new)
    for j in rows:
        if j <= o: rows[j].append(new)
ps = psis(d, a, xs); Te = list(rows[e]); assert len(Te) == nLe
n = len(c); rho = [vsum(wl*pad(r[2], n)[s] for wl, r in zip(W['W0'], Te)) for s in range(n)]; rho0 = rho
chain = []
for i in range(1, I_+1):
    R = Te[:nLe]+chain                       # L(e) and the chain rows rho_1..rho_(i-1)
    if 'W%d' % i in W: Wi = W['W%d' % i]
    else:                                    # e+1 functionals: certified square solve (this is also the front e)
        assert len(R) == e+1; Wi = [t[0] for t in gj_solve([[r[1][q] for r in R] for q in range(e+1)], [[ps[i][q+1]*Q(Fr(1, q+1))] for q in range(e+1)])]
    new = add_stage(e+1, xs[i-1], ps[i][:e+2], R, Wi, [-t for t in pad(rho, len(c))]); chain.append(new); rho = new[2]
n2 = len(c); rho = pad(rho, n2)
FR = Te[:nLe]+chain[:e+1-nLe]; assert len(FR) == e+1
gj_solve([[r[1][q] for r in FR] for q in range(e+1)], [[ONE] for q in range(e+1)])
log('second part: %d stages (opening %d + new %d + chain %d); A zt = C zt at every new stage (balls contain 0, <= %s); smallest |c_s - y| at the divisions %s' % (n2, N0, NST, I_, azcz[0].str(3, radius=False), minsep[0].str(3, radius=False)))
log('   front e = %d: the %d functionals of L(%d) and psi_1..psi_%d are independent on P_%d (certified %d x %d solve)' % (e, e+1, e, e+1-nLe, e, e+1, e+1))
marks = [ZERO, a]+[a*V(t) for t in RATIOS]; X2 = [1-d*t for t in c]
for t in rho: nz(t.v, 'rho_s contains 0')
for t in X2:
    for mk in marks: nz((t-mk).v, 'a node 1 - d c_s may equal a mark')
for i in range(NG):
    for j in range(i): nz((marks[i]-marks[j]).v, 'two marks may coincide')
log('   (H3): all %d entries of rho nonzero (smallest %s); no node 1 - d c_s is a mark (smallest distance %s); marks distinct (smallest distance %s)' % (n2, min(abs(t.v).abs_lower() for t in rho).str(3, radius=False), min(abs((t-mk).v).abs_lower() for t in X2 for mk in marks).str(3, radius=False), min(abs((marks[i]-marks[j]).v).abs_lower() for i in range(NG) for j in range(i)).str(3, radius=False)))
# ------------------------------------------------------------------ all words (depth-first)
checks = []
for o, f, r in [(o, [V(x) for x in f], [V(x) for x in r]) for o, f, r in OROWS]:
    checks.append(('opening row of order %d' % o, min(o, e+1), f, pad(r, n2)))
for t, (o, f, r) in enumerate(newrows): checks.append(('new stage %d' % (t+1), o, f, pad(r, n2)))
for t, (o, f, r) in enumerate(chain): checks.append(('chain row %d' % (t+1), o, f, pad(r, n2)))
checks.append(('rho_0', e, ps[0], pad(rho0, n2)))
for i in range(I_+1): checks.append(('rho C^%d' % i, e+1 if i <= I_-1 else e, ps[I_][i:], [V(rho[s].v*c[s].v**i) for s in range(n2)]))
NR = len(checks); RM = arb_mat(NR, n2, [t.v for name, o, f, r in checks for t in r]); ORDS = [o for name, o, f, r in checks]
FUN = [[t.v for t in f] for name, o, f, r in checks]
Am = arb_mat(n2, n2, [A[i][j].v if j < len(A[i]) else arb(0) for i in range(n2) for j in range(n2)]); Cm = arb_mat(n2, n2)
for i in range(n2): Cm[i, i] = c[i].v
worst = [arb(0)]*NR; ctrl = [arb(0)]; nwords = [0]
def visit(vec, co, L):
    nwords[0] += 1; val = RM*vec
    for q in range(NR):
        if L <= ORDS[q]:
            dv = val[q, 0]-Q(co)*FUN[q][L]
            if 0 not in dv: raise ArithmeticError('word of length %d fails for %s' % (L, checks[q][0]))
            worst[q] = max(worst[q], abs(dv).abs_upper())
        elif checks[q][0] == 'rho C^%d' % I_ and L == e+1: ctrl[0] = max(ctrl[0], abs(val[q, 0]-Q(co)*FUN[q][L]).abs_lower())
    if L < e+1:
        visit(Am*vec, co/(L+1), L+1); visit(Cm*vec, co, L+1)
visit(arb_mat(n2, 1, [t.v for t in zt]), Fr(1), 0)
log('[I, consistency] %d words of length <= %d: every row gives its functional on every word of length <= its order (all balls contain 0); largest |defect| %s' % (nwords[0], e+1, max(worst).str(3, radius=False)))
log('   rows tested: %d opening rows (orders capped at %d), %d new stages, %d chain rows, rho_0, rho C^i for i = 0..%d ((H1), (H2))' % (len(OROWS), e+1, NST, I_, I_))
log('   control: rho C^%d on words of length %d: largest lower bound of |defect| %s (> 0: not of order %d, as expected)' % (I_, e+1, ctrl[0].str(3, radius=False), e+1))
out = {'names': names, 'active': BX['active'], 'weights': WL, 'drop': {str(k+1): v for k, v in DROP.items()},
       'box': [[t.mid().str(700, radius=False), (t.rad()+abs(t.mid())*Q(Fr(1, 10**698))).str(5, radius=False)] for t in [q.v for q in z]],
       'note': 'all coordinates (fixed ones as exact decimals, radius from the 700-digit rounding only); radii include the rounding of the midpoints'}
json.dump(out, open(OUTF, 'w')); log('written', OUTF)
