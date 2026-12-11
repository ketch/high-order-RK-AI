"""Existence proof (Krawczyk test in FLINT balls) for an explicit RK method with D(1) and effective order p.

Usage: python3 cert.py METHODFILE p [cat] [--digits K] [--out NAME]
  cat: conditions on caterpillars only (linear problems).
  --rank-only [--leftnull]: only print the singular values of the Jacobian at the stored method (diagnostic).

Square system (see NOTES.md, Section 2):
  unknowns  a_ij (i > j), b_1..b_s, d(t) for t in F(p-1) (trees of order 3..p-1 with root degree >= 2,
            caterpillars only if cat), minus K coordinates a_ij fixed to decimals with K places;
  equations D(1): sum_{i>j} b_i a_ij - b_j (1 - c_j) = 0 (j = 1..s),  sum(b) - 1 = 0,
            E(t) = 0 for t in F(p), with d extended to H by d(.) = 0, d([v]) = -d(v o .).
The fixed coordinates are the a_ij columns left over by a column-pivoted QR of the Jacobian at the stored
method (pivoting restricted to the a_ij columns for the leftover ones).
Writes data/NAME.json (certified box: midpoints and radius, fixed values) and prints the log.
"""
import sys, os, json, time
from fractions import Fraction as Fr
import numpy as np
os.environ.setdefault('BALLC', os.path.join(os.path.dirname(os.path.abspath(__file__)), 'tmp', 'ballc.so'))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'checks', 'orders20_23_exact'))
import ballc as Z
import bseries as B

args = sys.argv[1:]
path, p = args[0], int(args[1]); cat = 'cat' in args
K = int(args[args.index('--digits')+1]) if '--digits' in args else 6
name = args[args.index('--out')+1] if '--out' in args else os.path.basename(path).replace('.txt', '')
Z.setprec(1200)
T0 = time.time()
def log(*a, **k): print(*a, flush=True)

s, astr, bstr = B.read_method(path)
AIDX = [(i, j) for i in range(2, s+1) for j in range(1, i)]
DFREE = B.free_trees(p-1, cat)
EQT = B.free_trees(p, cat)
TREES = [t for t in B.all_trees(p) if not cat or B.is_caterpillar(t)]
NU = len(AIDX) + s + len(DFREE)
log('method %s: s = %d, p = %d, %s' % (path, s, p, 'caterpillar trees only (linear problems)' if cat else 'all trees'))
log('unknowns: %d a_ij + %d b_i + %d d-values = %d; equations: %d D(1) + 1 + %d trees = %d'
    % (len(AIDX), s, len(DFREE), NU, s, len(EQT), s+1+len(EQT)))
E_EXACT = {t: Z.R(Fr(1, B.gamma(t))) for t in TREES}

def unpack(x):
    A = {k: x[i] for i, k in enumerate(AIDX)}
    b = x[len(AIDX):len(AIDX)+s]
    dfree = {t: x[len(AIDX)+s+i] for i, t in enumerate(DFREE)}
    return A, b, dfree

def character(A, b, trees):
    """b . Phi(t) on the given trees (subtree-closed)"""
    Phi = {}
    def phi(t):
        if t in Phi: return Phi[t]
        v = [Z.R(1)]*s
        for c in t:
            pc = phi(c); w = [Z.R(0)]*s
            for (i, j), a in A.items(): w[i-1] = w[i-1] + a*pc[j-1]
            v = [x*y for x, y in zip(v, w)]
        Phi[t] = v; return v
    return {t: Z.dot(b, phi(t)) for t in trees}

def eff_res(A, b, dfree, trees):
    alpha = character(A, b, TREES)
    d = B.h_extend(dfree, p-1, zero=Z.R(0))
    for t in TREES:
        if B.order(t) == p: d[t] = Z.R(0)     # cancels from E at order p (checked in verify.py)
    return {t: B.product(d, alpha, t, Z.R(1)) - B.product(E_EXACT, d, t, Z.R(1)) for t in trees}

def full_F(x):
    A, b, dfree = unpack(x)
    c = [sum((A[(i, j)] for j in range(1, i)), Z.R(0)) for i in range(1, s+1)]
    F = []
    for j in range(1, s+1):
        F.append(sum((b[i-1]*A[(i, j)] for i in range(j+1, s+1)), Z.R(0)) - b[j-1]*(1 - c[j-1]))
    F.append(sum(b, Z.R(0)) - 1)
    E = eff_res(A, b, dfree, EQT)
    F += [E[t] for t in EQT]
    return F

# ---- starting point: stored A, b; d by Gauss-Newton on the E equations with A, b fixed ----
x = [Z.R(Fr(astr.get(k, '0'))) for k in AIDX] + [Z.R(Fr(bstr[i])) for i in range(1, s+1)] + [Z.R(0)]*len(DFREE)
nab = len(AIDX)+s
for it in range(4):
    def Fd(y): return full_F(x[:nab]+list(y))
    f, J = Z.jac(Fd, x[nab:])
    J = [[Z.mid(a) for a in r] for r in J]; f = [Z.mid(a) for a in f]
    JT = list(zip(*J))
    N = [[Z.dot(list(JT[i]), list(JT[k])) for k in range(len(JT))] for i in range(len(JT))]
    g = [Z.dot(list(JT[i]), f) for i in range(len(JT))]
    step = Z.solve1(N, g)
    x = x[:nab] + [Z.mid(a-b_) for a, b_ in zip(x[nab:], step)]
    log('  d fit %d: max|F| %s, max|step| %s' % (it, Z.small(Z.biggest(f)), Z.small(Z.biggest(step))))
f0 = [Z.mid(a) for a in full_F(x)]
log('stored method with fitted d: max|F| = %s over %d equations' % (Z.small(Z.biggest(f0)), len(f0)))

# ---- choose the fixed coordinates ----
_, J = Z.jac(full_F, x)
Jf = np.array([[float(Z.mid(a).str(20, radius=False)) for a in r] for r in J])
m, n = Jf.shape
sv = np.linalg.svd(Jf, compute_uv=False)
log('Jacobian %d x %d: smallest singular values %s' % (m, n, ' '.join('%.2e' % v for v in sv[-4:])))
if '--rank-only' in args:
    import mpmath as mp
    mp.mp.dps = 60
    Jm = mp.matrix([[mp.mpf(Z.mid(a).str(70, radius=False)) for a in r] for r in J])
    svm = mp.svd_r(Jm, compute_uv=False)
    log('singular values at 60 digits (smallest 6): ' + ' '.join(mp.nstr(v, 3) for v in sorted(svm)[:6]))
    if '--leftnull' in args:
        U, S, V = mp.svd_r(Jm)
        k = min(range(len(S)), key=lambda i: S[i]); u = U.column(k)
        labels = ['D1_%d' % j for j in range(1, s+1)] + ['sum b'] + [B.show(t) for t in EQT]
        big = sorted(range(len(labels)), key=lambda i: -abs(u[i]))[:25]
        log('left null vector (largest 25 entries): ' + '; '.join('%s %s' % (labels[i], mp.nstr(u[i], 3)) for i in big))
    log('all singular values: ' + ' '.join('%.2e' % v for v in sv)); sys.exit(0)
# greedy column selection: pivoted Gram-Schmidt over all columns; then the leftover columns must be a_ij columns
cols = list(range(n)); chosen = []; Q = []
Jn = Jf / np.maximum(np.linalg.norm(Jf, axis=1, keepdims=True), 1e-300)
R = Jn.copy()
for k in range(m):
    norms = [np.linalg.norm(R[:, j]) if j not in chosen else -1 for j in cols]
    # prefer b and d columns (index >= len(AIDX)) when their norm is within a factor 10 of the best
    best = max(norms); cand = [j for j in cols if norms[j] >= best/10 and j >= len(AIDX)]
    j = cand[int(np.argmax([norms[c] for c in cand]))] if cand else int(np.argmax(norms))
    chosen.append(j); q = R[:, j]/np.linalg.norm(R[:, j])
    R = R - np.outer(q, q @ R)
fixed = sorted(set(cols)-set(chosen))
log('last pivot norm %.3e; fixed coordinates: %s' % (norms[chosen[-1]], [('a', AIDX[j]) if j < len(AIDX) else j for j in fixed]))
assert all(j < len(AIDX) for j in fixed), 'a fixed coordinate is not an a_ij'
fixval = {}
for j in fixed:
    fixval[j] = Fr(round(Fr(Z.mid(x[j]).str(40, radius=False))*10**K), 10**K)     # K decimal places
log('fixed values: %s' % {AIDX[j]: str(v) for j, v in fixval.items()})
free = [j for j in range(n) if j not in fixval]

def Fsq(y):
    z = [None]*n
    for j, v in fixval.items(): z[j] = Z.R(v)
    for j, v in zip(free, y): z[j] = v
    return full_F(z)

y = Z.newton(Fsq, [x[j] for j in free], 9, log=log)
# distance from the stored method
dist = Z.biggest([y[k]-x[j] for k, j in enumerate(free)])
log('Newton zero: distance from the stored method (a, b, d) %s' % Z.small(dist))
r = Fr(1, 10**60)
enc = Z.krawczyk(Fsq, y, r, log=log)
out = {'method': path, 'p': p, 's': s, 'cat': cat, 'AIDX': AIDX, 'DFREE': [B.show(t) for t in DFREE],
       'fixed': {str(j): [list(AIDX[j]), str(v)] for j, v in fixval.items()},
       'free': free, 'mid': [Z.mid(v).str(400, radius=False) for v in y], 'radius': '1e-60',
       'enclosure_maxrad': Z.small(Z.biggest([e.rad() for e in enc]))}
json.dump(out, open('data/%s.json.new' % name, 'w'), indent=1)
os.replace('data/%s.json.new' % name, 'data/%s.json' % name)
log('box written: data/%s.json; enclosure radius <= %s; %.1f s' % (name, out['enclosure_maxrad'], time.time()-T0))
