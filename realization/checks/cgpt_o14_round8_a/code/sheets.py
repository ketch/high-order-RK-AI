"""Numerical check [N] of the round-8 local table: all 324 sheets of the moving curve near a special fibre.

Check A of ChatGPT's round 8 (order 14, 24 stages, II-beta / II-beta).

At k = k* + eps exp(0.37 i) (k = 1/(eps exp(0.37 i)) at infinity), eps = 2^-EPS_EXP, the 324 roots X of the exact
curve C(k, X) (crt.cpp output, checked at rational points by curve_point.py) are computed in Arb midpoint arithmetic:
the exact special fibre is decomposed (squarefree factorization over Q; for the roots of q the norm C(k1,X)C(k2,X));
simple points are followed from k* by continuation; each cluster of multiplicity m (simple points closer than 2% are
absorbed) gives the m smallest roots of the Taylor polynomial C(k, X0 + Y) truncated at degree m + 60 (validated
isolation by cpolyroots.c), refined by Ehrlich-Aberth iteration and safeguarded Newton steps; sheets that are not
Newton fixed points are recomputed by Aberth iteration deflated by the others.  Checks: distinctness, Newton fixed
points, first two power sums (reported).  Then on each sheet:
  * D = the root of the cubic E with a common scale root c of the two scalar rows P, Q (all candidates from the
    roots of E and of P; smallest relative residual);
  * T, s, beta, the moments f and tau from the independent implementation origeq.py of round-7 check A;
  * local exponents e_q = d log|q| / d log|eps| for q = D, T, c, tau by a relative step 2^-STEP along the sheet.
On a branch with ramification e and order v(q) each of its e sheets has e_q -> v(q)/e, and the sum over the e sheets
is v(q) up to O(eps).

usage: python3 sheets.py CURVEQ IIB_JSON FIBRE EPS_EXP DPS STEP OUT.json
  FIBRE in {2, 1, 0, inf, q+, q-}; DPS decimal digits (mpmath; Arb uses 3.4 DPS + 1400 bits).
"""
import sys, json, time
import mpmath as mp
import flint
from origeq import Model, Cplx

curve_path, json_path, fibre, eexp, dps, step, out_path = sys.argv[1:8]
eexp, dps, step = int(eexp), int(dps), int(step)
E0 = int(sys.argv[8]) if len(sys.argv) > 8 else 3
SUB = int(sys.argv[9]) if len(sys.argv) > 9 else 8
mp.mp.dps = dps
import os
flint.ctx.prec = int(dps * 3.4) + 1400   # C(k, X) at a root cancels about 350 digits

vals = [int(x) for x in open(curve_path).read().split()]
assert len(vals) == 325 * 421
Crows = [vals[421 * i:421 * (i + 1)] for i in range(325)]

F = Cplx(mp)
model = Model(json_path, F)

def acb_of(z):
    z = mp.mpc(z)
    return flint.acb(flint.arb(mp.nstr(z.real, dps + 20)), flint.arb(mp.nstr(z.imag, dps + 20)))

OMEGA = flint.acb(0, flint.arb('0.37')).exp()

def offset(e):
    """2^-e times the direction OMEGA = exp(0.37 i) (a path off the real axis avoids real branch points)."""
    ea = flint.arb(2) ** flint.arb(flint.fmpq(-e.numerator, e.denominator))
    return ea * OMEGA

def kpoint(e, extra=None):
    """k at offset 2^-e (+ extra), e a Fraction or int; k = 1/offset at infinity."""
    o = offset(e) if extra is None else offset(e) + extra * OMEGA
    if fibre == 'inf':
        return 1 / o
    if fibre in ('q+', 'q-'):
        sg = 1 if fibre == 'q+' else -1
        ks = (15 + sg * flint.acb(0, 1) * flint.arb(15).sqrt()) / 12
        return ks + o
    return flint.arb(int(fibre)) + o

def mp_of(a):
    return mp.mpc(mp.mpf(a.real.mid().str(dps + 10, radius=False)), mp.mpf(a.imag.mid().str(dps + 10, radius=False)))

def mid(z):
    return flint.acb(z.real.mid(), z.imag.mid())

rows_k = [flint.acb_poly(row) for row in Crows]
rows_dk = [p.derivative() for p in rows_k]

def coeffs_in_X(ka):
    """C(k, X) as an acb_poly in X at k = ka."""
    return flint.acb_poly([mid(p(ka)) for p in rows_k])

def dk_in_X(ka):
    """dC/dk (k, X) as an acb_poly in X at k = ka."""
    return flint.acb_poly([mid(p(ka)) for p in rows_dk])

def C_and_dC(cs, X):
    v = mp.mpc(0); d = mp.mpc(0)
    for c in reversed(cs):
        d = d * X + v
        v = v * X + c
    return v, d

# ---- D and c on a sheet ----
A_ = [None, 54, -675, 3300, -7425, 7722, -3003]
B_ = [None, -54, 1350, -9900, 29700, -38610, 18018]
G_ = [None, 1566, -26550, 148500, -362340, 398970, -162162]

def rows_PQ(k, X, D):
    t, s, beta, u = (model.horner(Aco, k, X, D) for Aco in model.co)
    T, s, beta = t / u, s / u, beta / u
    n = [0] + [model.ev(v, k, X) for v in model.n]
    P = [2 * (D * s - 3 * (D + T)) * n[1] + (12 - 3 * s - beta) * n[2]] + [2 * D * T * A_[j] * n[j] for j in range(1, 7)]
    Q = [(6 - 2 * s - beta) * n[1]] + [mp.mpc(0)] * 7
    for j in range(1, 7):
        Q[j] += ((D * (s - 2) - 2 * T) * A_[j] + D * B_[j]) * n[j]
        Q[j + 1] += D * T * G_[j] * n[j]
    return P, Q

def polyval(p, x):
    v = mp.mpc(0)
    for c in reversed(p):
        v = v * x + c
    return v

def rel(p, x):
    num = abs(polyval(p, x))
    den = sum(abs(c) * abs(x) ** i for i, c in enumerate(p))
    return num / den

def linear_remainder(P, Q):
    """Euclidean chain of P (deg 6) and Q (deg 7) down to degree 1; returns the root of the linear remainder."""
    a, b = Q[:], P[:]
    while len(b) > 2:
        # a = q*b + r
        a = a[:]
        while len(a) >= len(b):
            f = a[-1] / b[-1]
            sh = len(a) - len(b)
            for i in range(len(b)):
                a[i + sh] -= f * b[i]
            a.pop()
        a, b = b, a
    return -b[0] / b[1]

def newton_poly(p, x, iters=80):
    dp = [i * c for i, c in enumerate(p)][1:]
    for _ in range(iters):
        dx = polyval(p, x) / polyval(dp, x)
        x -= dx
        if abs(dx) <= abs(x) * mp.mpf(10) ** (-dps + 20):
            break
    return x

def D_and_c(k, X):
    """D: the root of E with a common root c of P and Q; c: the root of P with the smallest relative Q residual
    (all roots of E and P by mpmath polyroots with extra precision)."""
    e = [model.ev(v, k, X) for v in model.E]
    Ds = mp.polyroots(e[::-1], maxsteps=2000, extraprec=dps)
    cand = []
    for D in Ds:
        D = newton_poly(e, D)
        P, Q = rows_PQ(k, X, D)
        for c in mp.polyroots(P[::-1], maxsteps=4000, extraprec=dps):
            c = newton_poly(P, c)
            cand.append((max(rel(P, c), rel(Q, c)), D, c))
    cand.sort(key=lambda z: z[0])
    return cand[0][1], cand[0][2], cand[0][0], cand[1][0]

def polish_D_c(k, X, D, c):
    """Newton on E for D and on P for c, from the values on the same sheet at the nearby k."""
    e = [model.ev(v, k, X) for v in model.E]
    D = newton_poly(e, D)
    P, Q = rows_PQ(k, X, D)
    c = newton_poly(P, c)
    return D, c, max(rel(P, c), rel(Q, c))

def quantities(k, X, D, c):
    st = model.state(k, X, D, c)
    tau, det = model.tau(st['f'], st['z'], details=True)
    return dict(D=D, T=st['T'], c=c, tau=tau, detH=det['detH'], u=st['u'],
                res=max(abs(r) for r in st['res']), memb=max(det['membership']))

t0 = time.time()
from fractions import Fraction as Fr

def newton(P, dP, X, iters=40, tolbits=None):
    tb = flint.ctx.prec // 2 if tolbits is None else tolbits
    for _ in range(iters):
        dX = mid(mid(P(X)) / mid(dP(X)))
        X = mid(X - dX)
        if abs(dX).mid() <= abs(X).mid() * flint.arb(2) ** (-tb) + flint.arb(2) ** (-flint.ctx.prec):
            break
    return X

def min_sep(Xs):
    best = None
    for i in range(len(Xs)):
        for j in range(i):
            v = (abs(Xs[i] - Xs[j]) / (1 + abs(Xs[i]))).mid()
            if best is None or v < best:
                best = v
    return best

import subprocess
HERE = os.path.dirname(os.path.abspath(__file__))

def polyroots_ext(coeffs, tag):
    """all roots of an acb_poly (coefficient list) by cpolyroots.c (validated isolation)"""
    fn = 'tmp_%s_%s.txt' % (fibre, tag)
    with open(fn, 'w') as fh:
        fh.write('%d\n' % (len(coeffs) - 1))
        for c in coeffs:
            fh.write('%s %s\n' % (c.real.mid().str(dps + 30, radius=False), c.imag.mid().str(dps + 30, radius=False)))
    out = subprocess.run([os.path.join(HERE, 'cpolyroots'), fn, str(flint.ctx.prec), '200000', str(dps + 10)],
                         capture_output=True, text=True, check=True).stdout.split('\n')
    n = len(coeffs) - 1
    assert out[n].startswith('isolated %d' % n), out[n]
    os.remove(fn)
    return [flint.acb(flint.arb(l.split()[0]), flint.arb(l.split()[1])) for l in out[:n]]

# ---- the exact special fibre: simple points and clusters (multiplicity m at X0, and at X = infinity) ----
def exact_fibre():
    if fibre in ('q+', 'q-'):
        qpoly = flint.fmpq_poly([10, -15, 6]); A = []; B = []
        for row in Crows:
            cs = (flint.fmpq_poly(row) % qpoly).coeffs() + [flint.fmpq(0)] * 2
            A.append(cs[0]); B.append(cs[1])
        A = flint.fmpq_poly(A); B = flint.fmpq_poly(B)
        N = A * A + flint.fmpq(15, 6) * A * B + flint.fmpq(10, 6) * B * B    # f(k1) f(k2)
        ks = kpoint(eexp) - offset(eexp)
        fA = flint.acb_poly([flint.acb(c) for c in A.coeffs()]); fB = flint.acb_poly([flint.acb(c) for c in B.coeffs()])
        f = lambda X: fA(X) + ks * fB(X)
        ks2 = flint.acb(15, 0) / 6 - ks                    # the conjugate root of q
        f2 = lambda X: fA(X) + ks2 * fB(X)
        simple, clusters = [], []
        c0, fac = N.numer().factor_squarefree()
        for g, m in fac:
            gA = flint.acb_poly([flint.acb(c) for c in g.coeffs()]); dgA = gA.derivative()
            for r, _ in g.complex_roots():
                r = newton(gA, dgA, mid(flint.acb(r)))     # complex_roots returns low-precision balls
                # decide which conjugate fibre the root belongs to: smallest |f| relative to the scale
                own = abs(f(r)).mid() < abs(f2(r)).mid()
                if m == 1:
                    if own:
                        simple.append(r)
                else:
                    if own:
                        clusters.append((r, m))
        assert len(simple) + sum(m for _, m in clusters) == 324, (len(simple), clusters)
        return simple, clusters, 0
    if fibre == 'inf':
        f = flint.fmpz_poly([row[420] for row in Crows])
    else:
        kk = int(fibre)
        f = flint.fmpz_poly([sum(c * kk ** j for j, c in enumerate(row)) for row in Crows])
    simple, clusters = [], []
    c0, fac = f.factor_squarefree()
    for g, m in fac:
        gA = flint.acb_poly([flint.acb(c) for c in g.coeffs()]); dgA = gA.derivative()
        for r, _ in g.complex_roots():
            r = newton(gA, dgA, mid(flint.acb(r)))         # complex_roots returns low-precision balls
            (simple.append(r) if m == 1 else clusters.append((r, m)))
    return simple, clusters, 324 - f.degree()

k = kpoint(eexp)
P = coeffs_in_X(k); dP = P.derivative()
simple, clusters, minf = exact_fibre()
# simple points of the special fibre close to a cluster centre are absorbed into that cluster (their sheets
# mix with the cluster's sheets at the working offset)
ABSORB = 0.02
newcl = []
for r, m in clusters:
    near = [x for x in simple if (abs(x - r) / (1 + abs(r))).mid() < ABSORB]
    simple = [x for x in simple if not (abs(x - r) / (1 + abs(r))).mid() < ABSORB]
    if near:
        print('cluster at %s: absorbing %d nearby simple points' % (r.mid().str(8), len(near)), flush=True)
    newcl.append((r, m + len(near)))
clusters = newcl
if minf:
    big = [x for x in simple if abs(x).mid() > 1 / ABSORB ** 2]
    simple = [x for x in simple if not abs(x).mid() > 1 / ABSORB ** 2]
    if big:
        print('infinity: absorbing %d large simple points' % len(big), flush=True)
    minf += len(big)
print('exact fibre: %d simple points, clusters %s, multiplicity at infinity %d'
      % (len(simple), [(c.mid().str(6), m) for c, m in clusters], minf), flush=True)
assert len(simple) + sum(m for _, m in clusters) + minf == 324
Xs = []
# simple points: first-order predictor from the special fibre, then Newton
ks = k - (offset(eexp) if fibre != 'inf' else 0)
# simple points of the special fibre: follow each from k* (offset 0) to the offset 2^-eexp in 31 geometric steps
# (offsets 2^-(eexp+60), 2^-(eexp+58), ..., 2^-eexp), predictor from dX/dk, Newton corrector
path = [eexp + 60 - 2 * j for j in range(31)]
Psteps = [(coeffs_in_X(kpoint(Fr(t))), dk_in_X(kpoint(Fr(t)))) for t in path]
for r in simple:
    X = r; kprev = ks
    for (Pt, Pkt), t in zip(Psteps, path):
        kt = kpoint(Fr(t))
        if kprev is ks:
            if fibre != 'inf':     # at infinity the first point (offset 2^-(eexp+60)) is reached from r by Newton
                P0 = coeffs_in_X(ks); X = mid(X - (kt - ks) * dk_in_X(ks)(X) / P0.derivative()(X))
        else:
            X = mid(X - (kt - kprev) * Pkt_prev(X) / Pt_prev.derivative()(X))
        X = newton(Pt, Pt.derivative(), X, iters=100)
        kprev, Pt_prev, Pkt_prev = kt, Pt, Pkt
    Xs.append(newton(P, dP, X))
# clusters: the m small roots of P(X0 + Y), from the truncation to degree m, polished on P
def aberth(P, dP, Ys, iters=300):
    """simultaneous Ehrlich-Aberth refinement of the roots Ys of P (repulsion among Ys prevents two of them
    from converging to the same root)"""
    Ys = list(Ys)
    for _ in range(iters):
        worst = flint.arb(0)
        for i in range(len(Ys)):
            ratio = mid(mid(P(Ys[i])) / mid(dP(Ys[i])))
            rep = sum((mid(1 / (Ys[i] - Ys[j])) for j in range(len(Ys)) if j != i), flint.acb(0))
            w = mid(ratio / (1 - ratio * rep))
            Ys[i] = mid(Ys[i] - w)
            rel_ = (abs(w) / (abs(Ys[i]) + flint.arb(2) ** (-flint.ctx.prec // 2))).mid()
            worst = rel_ if rel_ > worst else worst
        if worst < flint.arb(2) ** (-(flint.ctx.prec // 2)):
            break
    return Ys

EXTRA = 60
for r, m in clusters:
    H = P(flint.acb_poly([r, 1]))
    hc = H.coeffs()
    cand = polyroots_ext([mid(c) for c in hc[:m + EXTRA + 1]], 'c%d' % m)
    cand = sorted(cand, key=lambda y: abs(y).mid())[:m]
    Ys = aberth(H, H.derivative(), cand)
    Xs.extend(mid(r + Y) for Y in Ys)
if minf:
    pc = P.coeffs()
    R = flint.acb_poly([mid(c) for c in reversed(pc)])        # Z^324 P(1/Z)
    rc = R.coeffs()
    cand = polyroots_ext([mid(c) for c in rc[:minf + EXTRA + 1]], 'inf')
    cand = sorted(cand, key=lambda y: abs(y).mid())[:minf]
    Zs = aberth(R, R.derivative(), cand)
    Xs.extend(mid(1 / Z) for Z in Zs)
assert len(Xs) == 324
# safeguarded Newton polishing of every sheet: a step is taken only if it is below 1/4 of the distance to the
# nearest other sheet (so no sheet can move onto another one)
for sweep in range(60):
    moved = False
    for i in range(324):
        st = mid(mid(P(Xs[i])) / mid(dP(Xs[i])))
        if (abs(st) / (abs(Xs[i]) + 1)).mid() < flint.arb(2) ** (-(2 * flint.ctx.prec) // 3):
            continue
        nn = min((abs(Xs[i] - Xs[j])).mid() for j in range(324) if j != i)
        if abs(st).mid() < nn / 4:
            Xs[i] = mid(Xs[i] - st); moved = True
    if not moved:
        break
ms = min_sep(Xs)
print('all 324 sheets at offset 2^-%d: min relative separation %s, %.1f s' % (eexp, ms.str(3), time.time() - t0), flush=True)
if not ms > flint.arb(2) ** (-(2 * flint.ctx.prec) // 3):
    nsim_ = len(simple); ncl_ = sum(m for _, m in clusters)
    cat = lambda i: 'simple' if i < nsim_ else ('cluster' if i < nsim_ + ncl_ else 'infinity')
    for i in range(324):
        for j in range(i):
            if (abs(Xs[i] - Xs[j]) / (1 + abs(Xs[i]))).mid() <= ms * 2:
                print('   coinciding: %d (%s) and %d (%s), X = %s' % (i, cat(i), j, cat(j), Xs[i].mid().str(12)), flush=True)
    raise AssertionError('two sheets coincide')
# completeness: power sums
c = P.coeffs()
p1 = sum(Xs); p2 = sum(X * X for X in Xs)
e1 = -c[323] / c[324]; e2_ = c[322] / c[324]
# relative to the sums of absolute values (the power sums cancel strongly when roots are large)
q1 = abs(p1 - e1) / (1 + sum(abs(X) for X in Xs)); q2 = abs(p2 - (e1 * e1 - 2 * e2_)) / (1 + sum(abs(X * X) for X in Xs))
dPf = P.derivative()
steps_ = [(abs(P(X) / dPf(X)) / (abs(X) + 1)).mid() for X in Xs]
# sheets whose continuation went astray (not Newton fixed points): recompute them by Ehrlich-Aberth iteration on
# P with the repulsion of all other sheets (implicit deflation by the accepted roots)
bad = [i for i in range(324) if not steps_[i] < flint.arb(2) ** (-flint.ctx.prec // 3)]
if bad:
    print('recomputing %d sheets by deflated Aberth iteration' % len(bad), flush=True)
    for it in range(2000):
        worst = flint.arb(0)
        for i in bad:
            ratio = mid(mid(P(Xs[i])) / mid(dPf(Xs[i])))
            rep = sum((mid(1 / (Xs[i] - Xs[j])) for j in range(324) if j != i), flint.acb(0))
            w = mid(ratio / (1 - ratio * rep))
            Xs[i] = mid(Xs[i] - w)
            r_ = (abs(w) / (abs(Xs[i]) + 1)).mid()
            worst = r_ if r_ > worst else worst
        if worst < flint.arb(2) ** (-(2 * flint.ctx.prec) // 3):
            break
    print('   after %d iterations: %s' % (it + 1, [Xs[i].mid().str(10) for i in bad]), flush=True)
    steps_ = [(abs(P(X) / dPf(X)) / (abs(X) + 1)).mid() for X in Xs]
    ms = min_sep(Xs)
    assert ms > flint.arb(2) ** (-(2 * flint.ctx.prec) // 3), 'two sheets coincide after deflation'
worst_step = max(steps_)
print('largest relative Newton step at the 324 roots: %s' % worst_step.str(3), flush=True)
nsim = len(simple)
for i in sorted(range(324), key=lambda i: steps_[i], reverse=True)[:6]:
    print('   root %d (%s) X=%s step %s' % (i, 'simple' if i < nsim else 'cluster/inf', Xs[i].mid().str(10), steps_[i].str(3)), flush=True)
assert worst_step < flint.arb(2) ** (-flint.ctx.prec // 3)
print('power sums: relative errors %s %s' % (q1.mid().str(3), q2.mid().str(3)), flush=True)
POWER_SUMS_OK = bool(q1 < flint.arb(2) ** (-flint.ctx.prec // 3) and q2 < flint.arb(2) ** (-flint.ctx.prec // 3))
if not POWER_SUMS_OK:
    # reported, not fatal: the clusters are checked separately (m distinct Newton fixed points each)
    print('WARNING: power sums do not match; the set of simple sheets may be incomplete', flush=True)
ka1 = k
E0 = SUB = None
ka2 = kpoint(eexp, flint.arb(2) ** (-eexp - step))
eps = mp.mpf(2) ** (-eexp)
h = eps * mp.mpf(2) ** (-step)
k1, k2 = mp_of(ka1), mp_of(ka2)
P2 = coeffs_in_X(ka2); dP2 = P2.derivative(); dP1 = P.derivative(); Pk1 = dk_in_X(ka1)
sheets = []
for r in Xs:
    X1a = newton(P, dP1, r)
    X1 = mp_of(X1a)
    D1, c1, res1, sep1 = D_and_c(k1, X1)
    q1 = quantities(k1, X1, D1, c1)
    X2a = newton(P2, dP2, mid(X1a - (ka2 - ka1) * Pk1(X1a) / dP1(X1a)))
    X2 = mp_of(X2a)
    D2, c2, res2 = polish_D_c(k2, X2, D1, c1)
    q2 = quantities(k2, X2, D2, c2)
    lr = mp.log(abs(eps + h) / abs(eps))
    ex = {key: float(mp.log(abs(q2[key]) / abs(q1[key])) / lr) for key in ('D', 'T', 'c', 'tau', 'detH', 'u')}
    ex['X'] = float(mp.log(abs(X2 - X1) / abs(k2 - k1)) / mp.log(eps) + 1) if fibre != 'inf' else None
    sheets.append(dict(X=[float(X1.real), float(X1.imag)], Xk=[float((X1 / k1).real), float((X1 / k1).imag)],
                       c=float(mp.log10(abs(c1))), tau=float(mp.log10(abs(q1['tau']))) if q1['tau'] != 0 else None,
                       ex=ex, selres=float(mp.log10(res1 + mp.mpf(10)**(-dps))), selsep=float(mp.log10(sep1 + mp.mpf(10)**(-dps))),
                       rowres=float(mp.log10(q1['res'] + mp.mpf(10)**(-dps))), memb=float(mp.log10(q1['memb'] + mp.mpf(10)**(-dps))),
                       res2=float(mp.log10(res2 + mp.mpf(10)**(-dps)))))
json.dump(dict(power_sums_ok=POWER_SUMS_OK, fibre=fibre, eps_exp=eexp, dps=dps, step=step, E0=E0, SUB=SUB, sheets=sheets, seconds=time.time() - t0),
          open(out_path, 'w'))
print('done %d sheets in %.1f s' % (len(sheets), time.time() - t0))
