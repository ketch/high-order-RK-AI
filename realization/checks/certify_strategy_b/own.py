"""Checker B of realization/certify_strategy/STRATEGY.md, Section 5: own formulation of the second-part stage conditions and
a certified rank of its Jacobian (FLINT balls through python-flint).

Formulation (Lemma A of realization/nonlinear/build/NOTES.md, written in "row space" form, i.e. with the rows g and m' of
Lemma A as unknown combinations of the available rows):
  stage k (order o, node y, functional f = moments f(1), ..., f(s^o)):
     f(J .)      = sum_rho alpha_rho rho   on P_(o-1)      (o equations; the k-row g of order o-1)
     f((s-y) .)  = sum_rho beta_rho rho    on P_(o-1)      (o equations; the good row m' of order o-1)
  rho runs over the functionals available at order o-1: those of the opening (computed here from its tableau by words,
  not from the bookkeeping of openings.py) and f_l restricted to P_(o-1) for every earlier new stage with o_l >= o-1.
  chain (Theorem E with the chain stages of Lemma D of BUILD): psi_0 = sum gamma rho on P_e; psi_i(J .) = sum gamma rho on P_e,
  i = 1..I, where the rows at order e include psi_0 (order e) and psi_1..psi_(i-1) (order e+1).
Unknowns: d, chain nodes x_i, y_k, f_k (all moments, no gauge fixed), alpha, beta, gamma (one coefficient per row of a basis).
For every block the coefficients are eliminated by a certified nonsingular pivot block of the row matrix (exact row operations
on the Jacobian), so rank J = sum of the pivot sizes + rank Jred, with Jred the Jacobian of the projected equations
(one per vector of the pivot basis of U(o-1)) with respect to d, x, y_k, f_k.  Derivatives are exact (no differences).

usage: python3 own.py SECOND.json OPEN.json EPS_EXP|point [PREC]
  OPEN.json from mkopen.py.  EPS_EXP: all unknowns d, x, y, f and the marks become balls of radius 10^-EPS_EXP around the stored decimals.
"""
import sys, json, time
import mpmath as mp
from mpmath import mpf
from flint import arb, arb_mat, ctx

t0 = time.time()
D = json.load(open(sys.argv[1])); OPN = json.load(open(sys.argv[2]))
EPS = None if sys.argv[3] == 'point' else int(sys.argv[3])
ctx.prec = int(sys.argv[4]) if len(sys.argv) > 4 else 640
mp.mp.dps = 160
e, I, K = D['e'], D['I'], D['K']; ORD = [s[0] for s in D['stages']]; NS = len(ORD)
print("file", sys.argv[1], "order", K+e+3, "e", e, "I", I, "new stages", NS, "prec", ctx.prec, "eps", 'point' if EPS is None else '1e-%d' % EPS)

# ------------------------------------------------------------------ mpmath helpers (selection only; nothing is decided by them)
def nrm(v): return mp.sqrt(mp.fsum(t*t for t in v))
def gs_add(Q, v, tol):
    w = list(v); n0 = nrm(w)
    if n0 == 0: return False
    for _ in range(2):
        for q in Q:
            c = mp.fdot(w, q); w = [a-c*b for a, b in zip(w, q)]
    nw = nrm(w)
    if nw <= tol*n0: return False
    Q.append([a/nw for a in w]); return True
def piv(M, tol):
    """complete pivoting on a list of rows; returns (pivot rows, pivot columns) of a well-conditioned nonsingular block"""
    A = [list(r) for r in M]; m = len(A); n = len(A[0]) if m else 0; rows = list(range(m)); cols = list(range(n)); pr, pc = [], []
    big = max([abs(t) for r in A for t in r] + [mpf(0)])
    for k in range(min(m, n)):
        best = (mpf(0), None, None)
        for i in range(k, m):
            for j in range(k, n):
                if abs(A[i][j]) > best[0]: best = (abs(A[i][j]), i, j)
        if best[1] is None or best[0] <= tol*big: break
        _, i, j = best; A[k], A[i] = A[i], A[k]; rows[k], rows[i] = rows[i], rows[k]
        for r in A: r[k], r[j] = r[j], r[k]
        cols[k], cols[j] = cols[j], cols[k]
        for i2 in range(k+1, m):
            if A[i2][k]:
                f = A[i2][k]/A[k][k]; A[i2] = [a-f*b for a, b in zip(A[i2], A[k])]
        pr.append(rows[k]); pc.append(cols[k])
    return pr, pc
def nullsp(M, n, tol):
    """basis of {v in R^n : M v = 0} (M: list of rows of length n)"""
    if not M: return [[mpf(1) if i == j else mpf(0) for i in range(n)] for j in range(n)]
    pr, pc = piv(M, tol); A = mp.matrix([[M[i][j] for j in pc] for i in pr]); out = []
    for j in range(n):
        if j in pc: continue
        x = mp.lu_solve(A, mp.matrix([-M[i][j] for i in pr])); v = [mpf(0)]*n; v[j] = mpf(1)
        for t, p in enumerate(pc): v[p] = x[t]
        out.append(v)
    return out
def tompf(x):
    m, ex = x.mid().man_exp(); return mp.ldexp(mpf(int(m)), int(ex))

# ------------------------------------------------------------------ 1. available functionals of the opening, from its tableau
A0 = [[mpf(v) for v in r] for r in OPN['A']]; c0 = [mpf(v) for v in OPN['c']]; z0 = [mpf(v) for v in OPN['z']]; n0 = len(c0)
JM = e+1
def opening_spaces():
    """M[j]: basis of the functionals mu on P_j with a row r such that r w(A,C) z = mu(w(J,t)1) for all words |w| <= j.
    The pairs (w(A,C)z, w(J,t)1) span S_j; S_(j+1) = S_j + (A+J)S_j + (C+t)S_j."""
    tol = mpf(10)**-90; Q = []; gs_add(Q, z0+[mpf(1)]+[mpf(0)]*JM, tol); B = {}
    for L in range(JM+1):
        B[L] = [list(q) for q in Q]
        if L == JM: break
        for q in B[L]:
            a, p = q[:n0], q[n0:]
            assert all(t == 0 for t in p[L+1:])
            Aa = [mp.fdot(A0[i], a) for i in range(n0)]; Jp = [mpf(0)]+[p[i]/(i+1) for i in range(JM)]
            Ca = [c0[i]*a[i] for i in range(n0)]; tp = [mpf(0)]+p[:JM]
            gs_add(Q, Aa+Jp, tol); gs_add(Q, Ca+tp, tol)
    M, U = {}, {}
    for j in range(JM+1):
        N = nullsp([q[:n0+j+1] for q in B[j]], n0+j+1, mpf(10)**-80)
        Mq = []
        for v in N: gs_add(Mq, [-t for t in v[n0:]], mpf(10)**-80)
        M[j] = Mq; U[j] = nullsp(Mq, j+1, mpf(10)**-80)
    return M, U, {L: len(B[L]) for L in B}
MO, UO, dimS = opening_spaces()
print("opening: dim S_j (span of word pairs)", [dimS[j] for j in range(JM+1)])
print("opening: dim U(j) from the tableau (words)     ", [len(UO[j]) for j in range(JM+1)])
# the bookkeeping rows of openings.py, for comparison only
book = [(o, [mpf(v) for v in f]) for o, f in OPN['rows']]
def ubook(j):
    rows = [f[:j+1]+[mpf(0)]*(j+1-len(f[:j+1])) for o, f in book if o >= j]; return nullsp(rows, j+1, mpf(10)**-80)
print("opening: dim U(j) from the rows of openings.py ", [len(ubook(j)) for j in range(JM+1)])
worst = mpf(0)
for o, f in book:
    for j in range(min(o, JM)+1):
        v = f[:j+1]; Q = [list(q) for q in MO[j]]; w = list(v)
        for q in Q:
            c = mp.fdot(w, q); w = [a-c*b for a, b in zip(w, q)]
        worst = max(worst, nrm(w)/max(nrm(v), mpf(10)**-300))
print("opening: every bookkeeping row lies in the word span: max relative residual", mp.nstr(worst, 3))

# ------------------------------------------------------------------ 2. balls for the data and the unknowns
RO = mpf(10)**-150
def ball(s, r=None):
    if r is None: r = EPS
    return arb(s) if r is None else arb(arb(s).mid(), arb(10)**(-r))
def mball(x): return arb(arb(mp.nstr(x, 155)).mid(), arb(10)**-150)
OPB = {j: [[mball(t) for t in q] for q in MO[j]] for j in MO}             # opening functionals, radius 1e-150 (computed at 160 digits)
d = ball(D['d']); xs = [ball(t) for t in D['x']]; marks = [arb(0)]+[ball(t) for t in D['marks']]     # marks: the stored decimals, balls of the same radius as the unknowns
Y = [ball(s[1]) for s in D['stages']]; F = [[ball(t) for t in s[2]] for s in D['stages']]
assert all(len(F[k]) == ORD[k]+1 for k in range(NS))
# columns of Jred: d, x_1..x_I, then (y_k, f_k[0..o_k]) per stage
col = {('d',): 0}
for i in range(I): col[('x', i)] = 1+i
nc = 1+I
for k in range(NS):
    col[('y', k)] = nc; nc += 1
    for m in range(ORD[k]+1): col[('f', k, m)] = nc; nc += 1
NG = 1+I                                                                    # gradient length of the chain quantities (d, x)

# ------------------------------------------------------------------ 3. psi_i with gradients in (d, x)
class Dl:
    __slots__ = ('v', 'g')
    def __init__(s, v, g=None): s.v = v; s.g = g if g is not None else [arb(0)]*NG
    def __add__(s, o): o = o if isinstance(o, Dl) else Dl(arb(o)); return Dl(s.v+o.v, [a+b for a, b in zip(s.g, o.g)])
    __radd__ = __add__
    def __sub__(s, o): o = o if isinstance(o, Dl) else Dl(arb(o)); return Dl(s.v-o.v, [a-b for a, b in zip(s.g, o.g)])
    def __mul__(s, o):
        o = o if isinstance(o, Dl) else Dl(arb(o)); return Dl(s.v*o.v, [s.v*b+o.v*a for a, b in zip(s.g, o.g)])
    __rmul__ = __mul__
    def __truediv__(s, o):
        o = o if isinstance(o, Dl) else Dl(arb(o)); q = s.v/o.v; return Dl(q, [(a-q*b)/o.v for a, b in zip(s.g, o.g)])
def var(v, i): g = [arb(0)]*NG; g[i] = arb(1); return Dl(v, g)
def pmul(a, b):
    r = [Dl(arb(0)) for _ in range(len(a)+len(b)-1)]
    for i, u in enumerate(a):
        for j, w in enumerate(b): r[i+j] = r[i+j]+u*w
    return r
dD = var(d, 0); xD = [var(xs[i], 1+i) for i in range(I)]
def psis():
    """psi_I(p) = int_0^(1/d) prod_(m in {0} u marks) (1-m-d t) p(t) dt (Theorem E: psi(f) = int_0^1 pi(1-s) f(s) ds, s = d t, up to
    the factor d); psi_(i-1)(p) = psi_i((t-x_i) p).  Moments psi_i(t^k), k = 0..e+1."""
    w = [Dl(arb(1))]
    for m in marks: w = pmul(w, [Dl(1-m), Dl(arb(0))-dD])
    Rr = Dl(arb(1))/dD; out = [None]*(I+1)
    powR = [Dl(arb(1))]
    for _ in range(len(w)+I+e+4): powR.append(powR[-1]*Rr)
    for i in range(I, -1, -1):
        out[i] = [sum((c*powR[k+j+1]/(k+j+1) for j, c in enumerate(w)), Dl(arb(0))) for k in range(e+2)]
        if i: w = pmul(w, [Dl(arb(0))-xD[i-1], Dl(arb(1))])
    return out
PSI = psis()

# ------------------------------------------------------------------ 4. blocks: pivot elimination of alpha, beta, gamma
rows_J = []; vals = []; info = []; dropped_D = []          # rows of Jred as dicts col -> arb; values of the projected equations
def avail_stage(k, j):
    """functionals available at order j before stage k: ('o', idx) opening, ('f', l) earlier stage"""
    out = [(('o', t), OPB[j][t]) for t in range(len(OPB[j]))]
    for l in range(k):
        if ORD[l] >= j: out.append((('f', l), F[l][:j+1]))
    return out
def pivots(cand, j):
    """cand: list of (label, functional on P_j). Returns pivot rows I, pivot candidates, the arb inverse of the pivot block"""
    Mm = [[tompf(f[i]) for (_, f) in cand] for i in range(j+1)]
    pr, pc = piv(Mm, mpf(10)**-60)
    if not pr: return [], [], None
    B = arb_mat([[cand[c][1][i] for c in pc] for i in pr]); Bi = B.inv()      # raises if not certified nonsingular
    return pr, pc, Bi
def eliminate(cand, j, vec, dvec, name):
    """vec: list (length j+1) of arb values (left side); dvec(i): dict col -> arb derivative of vec[i] (own columns);
    cand rows: each label ('f', l) contributes -coef * delta in the columns f_l; chain rows ('p', m) contribute through dpsi.
    Returns the number of pivots and appends the projected rows."""
    pr, pc, Bi = pivots(cand, j)
    r = len(pr); free = [i for i in range(j+1) if i not in pr]
    if r:
        coef = Bi*arb_mat([[vec[i]] for i in pr]); coef = [coef[t, 0] for t in range(r)]
    wrows = {}
    for i in free:
        if r:
            wi = arb_mat([[cand[c][1][i] for c in pc]])*Bi; wi = [wi[0, t] for t in range(r)]
        else: wi = []
        wrows[i] = wi
        row = dict(dvec(i))
        for t, i2 in enumerate(pr):
            for cc, v in dvec(i2).items(): row[cc] = row.get(cc, arb(0)) - wi[t]*v
        val = vec[i]-sum((wi[t]*vec[i2] for t, i2 in enumerate(pr)), arb(0))
        for t, c in enumerate(pc):
            lab = cand[c][0]
            if lab[0] == 'f':                                        # rho = f_l restricted: d rho_i / d f_l[i] = 1
                l = lab[1]
                cc = col[('f', l, i)]; row[cc] = row.get(cc, arb(0)) - coef[t]
                for t2, i2 in enumerate(pr):
                    cc = col[('f', l, i2)]; row[cc] = row.get(cc, arb(0)) + coef[t]*wi[t2]
            elif lab[0] == 'p':                                      # rho = psi_m restricted to P_e
                m = lab[1]; g = [PSI[m][i].g[q]-sum((wi[t2]*PSI[m][i2].g[q] for t2, i2 in enumerate(pr)), arb(0)) for q in range(NG)]
                for q in range(NG):
                    cc = 0 if q == 0 else col[('x', q-1)]; row[cc] = row.get(cc, arb(0)) - coef[t]*g[q]
        rows_J.append(row); vals.append(val)
    return r, free, wrows

for k in range(NS):
    o = ORD[k]; f = F[k]; y = Y[k]; cand = avail_stage(k, o-1)
    a = [f[i+1]/(i+1) for i in range(o)]
    b = [f[i+1]-y*f[i] for i in range(o)]
    da = lambda i, k=k: {col[('f', k, i+1)]: arb(1)/(i+1)}
    def db(i, k=k, f=f, y=y):
        r = {col[('f', k, i+1)]: arb(1), col[('f', k, i)]: -y, col[('y', k)]: -f[i]}; return r
    n_before = len(rows_J)
    rA, freeA, wA = eliminate(cand, o-1, a, da, 'A')
    nA = len(rows_J)-n_before
    rB, freeB, wB = eliminate(cand, o-1, b, db, 'B')
    # Lemma D prediction: dim U(o-2) at this stage; the vectors J g, g in U(o-2), in the pivot basis of U(o-1)
    cand2 = avail_stage(k, o-2); M2 = [[tompf(t) for t in fn] for _, fn in cand2]
    U2 = nullsp(M2, o-1, mpf(10)**-60) if o >= 2 else []
    info.append(('stage %d' % (k+1), o, len(freeA), len(U2), nA, rA, n_before, freeB))
    if U2:
        # coordinates of J g at the non-pivot positions (the pivot-form basis u^(i), i free, has u^(i)_i' = delta for free i')
        Jg = [[mpf(0)]+[g[i]/(i+1) for i in range(o-1)] for g in U2]
        Mjg = [[v[i] for i in freeB] for v in Jg]
        prj, pcj = piv(Mjg, mpf(10)**-40)
        assert len(pcj) == len(U2), "J U(o-2) not independent on the free coordinates"
        base = n_before+nA
        for t in pcj: dropped_D.append(base+t)                # B-rows of the free coordinates chosen for J U(o-2)
# chain
candE = avail_stage(NS, e)
c0v = [PSI[0][i].v for i in range(e+1)]
n_before = len(rows_J)
r0, free0, _ = eliminate(candE, e, c0v, lambda i: {(0 if q == 0 else col[('x', q-1)]): PSI[0][i].g[q] for q in range(NG)}, 'C0')
info.append(('chain 0', e, len(free0), 0, len(rows_J)-n_before, r0, n_before, None))
chainrows = [(('p', 0), [PSI[0][i].v for i in range(e+1)])]
for l in range(1, I+1):
    cand = candE+chainrows
    vec = [PSI[l][i+1].v/(i+1) for i in range(e+1)]
    dv = lambda i, l=l: {(0 if q == 0 else col[('x', q-1)]): PSI[l][i+1].g[q]/(i+1) for q in range(NG)}
    n_before = len(rows_J)
    rl, freel, _ = eliminate(cand, e, vec, dv, 'C%d' % l)
    info.append(('chain %d' % l, e+1, len(freel), 0, len(rows_J)-n_before, rl, n_before, None))
    chainrows.append((('p', l), [PSI[l][i].v for i in range(e+1)]))
pE, _, _ = pivots(candE+chainrows, e)
print("U(e) after the chain: dim", e+1-len(pE))

E_red = len(rows_J); Dn = len(dropped_D)
Eown = sum(2*o for o in ORD)+(e+1)*(I+1); piv_total = Eown-E_red
print("own equations (row-space form): %d; eliminated by certified pivot blocks: %d; projected equations: %d; Lemma D predicts %d dependent" % (Eown, piv_total, E_red, Dn))
for name, o, dU, dU2, neq, r, nb, _ in info:
    print("  %-9s order %2d  dim U(o-1) %2d  dim U(o-2) %2d  projected eq %2d  pivots %2d" % (name, o, dU, dU2, neq, r))
vmax = max(abs(v).upper() for v in vals)
print("max |projected equation| at the stored point (upper bound):", vmax.str(3, radius=False))
print("columns of Jred:", nc, " time %.0f s" % (time.time()-t0)); sys.stdout.flush()

# ------------------------------------------------------------------ 5. certified rank of Jred
keep = [i for i in range(E_red) if i not in set(dropped_D)]
def mrow(i): return [tompf(rows_J[i].get(c, arb(0))) for c in range(nc)]
mp.mp.dps = 50
Mk = [mrow(i) for i in keep]
cs = [max([abs(r[c]) for r in Mk]+[mpf(10)**-300]) for c in range(nc)]          # column scaling for the selection only
gmax = max(cs); zc = [c for c in range(nc) if cs[c] < mpf(10)**-100*gmax]           # columns that vanish up to the error of the opening data
print("columns zero up to 1e-100 (not used as pivots):", len(zc), "(the f_k(1) columns: E_0 kills U(o-1))", sorted(set(zc)) == sorted(col[('f', k, 0)] for k in range(NS)))
Mk = [[(r[c]/cs[c] if c not in zc else mpf(0)) for c in range(nc)] for r in Mk]
Mk = [[t/max(abs(u) for u in r) for t in r] for r in Mk]
print("selecting columns (complete pivoting, 50 digits) ..."); sys.stdout.flush()
pr, pc = piv(Mk, mpf(10)**-40)
print("numerical rank of the kept rows:", len(pr), "of", len(keep), " time %.0f s" % (time.time()-t0)); sys.stdout.flush()
pc = sorted(pc); m = len(keep)
if len(pr) == m:
    Msq = arb_mat([[rows_J[i].get(c, arb(0)) for c in pc] for i in keep])
    X = Msq.mid().inv()
    Id = arb_mat(m, m)
    for i in range(m): Id[i, i] = 1
    Ered = Id - X*Msq
    nrm_inf = max(sum((abs(Ered[i, j]) for j in range(m)), arb(0)).upper() for i in range(m))
    nX = max(sum((abs(X[i, j]) for j in range(m)), arb(0)).upper() for i in range(m))
    print("certificate: m = %d, ||I - X M||_inf <= %s, ||X||_inf <= %s  ->  %s" % (m, nrm_inf.str(3, radius=False), nX.str(3, radius=False),
          "M NONSINGULAR on the whole ball (rank Jred >= %d)" % m if nrm_inf < 1 else "NOT CERTIFIED"))
    # dependent rows: distance to the span of the kept rows (coefficients from the square block, residual over all columns)
    if EPS is None and Dn:
        Kmat = arb_mat([[rows_J[i].get(c, arb(0)) for c in range(nc)] for i in keep])
        res = []
        for i in dropped_D:
            ri = arb_mat([[rows_J[i].get(c, arb(0)) for c in pc]]); cf = ri*X        # approximate coefficients (exact arithmetic on them)
            full = arb_mat([[rows_J[i].get(c, arb(0)) for c in range(nc)]]) - cf*Kmat
            rn = max(abs(full[0, j]).upper() for j in range(nc)); sz = max(abs(rows_J[i].get(c, arb(0))).upper() for c in range(nc))
            res.append((rn/sz))
        print("Lemma D rows: max over the %d rows of max|row - c * kept rows| / max|row| <= %s" % (Dn, max(res).str(3, radius=False)))
    print("rank Jred = %d (certified >= on the ball; <= at exact zeros by Lemma D); rank of the own system = %d + %d = %d of %d equations" % (m, piv_total, m, piv_total+m, Eown))
print("done, %.0f s" % (time.time()-t0))
