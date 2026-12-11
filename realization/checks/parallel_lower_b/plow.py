"""Checker B of realization/parallel/lower/NOTES.md: own code (written from the definitions, not from profile.py).

Exact arithmetic over Q (fractions.Fraction) for rational tableaux (midpoint and Euler extrapolation); mpmath with a
rank tolerance for the stored float tableaux.  Conventions (NOTES.md, Notation):
  schedule g: stage -> step in {0..D-1}, a_ik != 0 => g(k) < g(i); stage 0 (python index) is stage 1, at step 0.
  V_j = columns vanishing at every stage of step < j.  A_j(k) = phi(E_k cap V_j), g_k(j) = dim A_j(k).
  pivots of a column space X at step l = dim(X cap V_l) - dim(X cap V_{l+1}).
  R_{<=m} = rows vanishing at every stage of step > m; last pivots of Y at l = dim(Y cap R_<=l) - dim(Y cap R_<=l-1).
"""
from fractions import Fraction as Fr
import itertools, random
import mpmath

# ---------------------------------------------------------------- arithmetic helpers
class Field:
    def __init__(self, exact=True, tol=None):
        self.exact = exact
        self.tol = tol
    def iszero(self, x):
        if self.exact:
            return x == 0
        if isinstance(x, Fr):
            x = mpmath.mpf(x.numerator) / x.denominator
        return abs(x) <= self.tol
    def zero(self):
        return Fr(0) if self.exact else mpmath.mpf(0)
    def one(self):
        return Fr(1) if self.exact else mpmath.mpf(1)

def echelon(vectors, order, F):
    """Row echelon basis of span(vectors), with coordinates scanned in the given order.
    Returns list of (pivot_position_in_order, vector).  Each basis vector is zero at all coordinates that come
    before its pivot in 'order'."""
    basis = []  # list of (pos, vec) with vec[order[pos]] = 1
    for v in vectors:
        v = list(v)
        for pos, bv in basis:
            x = v[order[pos]]
            if not F.iszero(x):
                v = [vi - x * bi for vi, bi in zip(v, bv)]
        # find first nonzero in order
        piv = None
        if F.exact:
            for pos, idx in enumerate(order):
                if v[idx] != 0:
                    piv = pos; break
        else:
            # numeric: choose the first coordinate whose size is above tolerance
            for pos, idx in enumerate(order):
                if not F.iszero(v[idx]):
                    piv = pos; break
        if piv is None:
            continue
        x = v[order[piv]]
        v = [vi / x for vi in v]
        if not F.exact:
            for pos2, idx in enumerate(order[:piv]):
                v[idx] = mpmath.mpf(0)
        basis.append((piv, v))
    return basis

def rank(vectors, F):
    if not vectors:
        return 0
    n = len(vectors[0])
    return len(echelon(vectors, list(range(n)), F))

# ---------------------------------------------------------------- polynomials (coefficient lists, length = maxdeg+1)
def pJ(P):            # integral from 0
    out = [0] * (len(P) + 1)
    for d, a in enumerate(P):
        out[d + 1] = a / (d + 1) if not isinstance(a, int) else Fr(a, d + 1)
    return out

def pJstar(P):        # integral from t to 1:  sum a_d (1 - t^{d+1})/(d+1)
    out = [0] * (len(P) + 1)
    for d, a in enumerate(P):
        q = a / (d + 1) if not isinstance(a, int) else Fr(a, d + 1)
        out[0] += q
        out[d + 1] -= q
    return out

def pt(P):
    return [0] + list(P)

def pad(P, n):
    P = list(P) + [0] * (n - len(P))
    assert len(P) == n
    return P

# ---------------------------------------------------------------- tableaux
def gragg(seq):
    """Midpoint (Gragg) extrapolation without smoothing, step numbers seq (even), as one explicit RK tableau.
    Returns A, b, info (info[i] = (sequence index, position)).  Order 2*len(seq) [classical]."""
    stages = [(None, 0)]
    for j, n in enumerate(seq):
        for i in range(1, n):
            stages.append((j, i))
    s = len(stages)
    idx = {st: k for k, st in enumerate(stages)}
    A = [[Fr(0)] * s for _ in range(s)]
    def ycoef(j, i, n):
        # y_i of sequence j as y0 + h * sum coef[l] K_l, h = 1/n; K_0 = stage 0
        h = Fr(1, n)
        coef = {}
        if i % 2 == 1:
            coef[0] = h
        for l in range(1, i):
            if (i - 1 - l) % 2 == 0:
                coef[l] = coef.get(l, 0) + 2 * h
        return coef
    for j, n in enumerate(seq):
        for i in range(1, n):
            row = idx[(j, i)]
            for l, v in ycoef(j, i, n).items():
                col = 0 if l == 0 else idx[(j, l)]
                A[row][col] += v
    # extrapolation weights in h^2
    w = []
    for j, nj in enumerate(seq):
        wj = Fr(1)
        for l, nl in enumerate(seq):
            if l != j:
                wj *= Fr(nj * nj, nj * nj - nl * nl)
        w.append(wj)
    b = [Fr(0)] * s
    for j, n in enumerate(seq):
        for l, v in ycoef(j, n, n).items():
            col = 0 if l == 0 else idx[(j, l)]
            b[col] += w[j] * v
    return A, b, stages

def euler(seq):
    """Euler extrapolation, step numbers seq, one tableau; order len(seq)."""
    stages = [(None, 0)]
    for j, n in enumerate(seq):
        for i in range(1, n):
            stages.append((j, i))
    s = len(stages)
    idx = {st: k for k, st in enumerate(stages)}
    A = [[Fr(0)] * s for _ in range(s)]
    for j, n in enumerate(seq):
        for i in range(1, n):
            row = idx[(j, i)]
            for l in range(i):
                col = 0 if l == 0 else idx[(j, l)]
                A[row][col] += Fr(1, n)
    w = []
    for j, nj in enumerate(seq):
        wj = Fr(1)
        for l, nl in enumerate(seq):
            if l != j:
                wj *= Fr(nj, nj - nl)
        w.append(wj)
    b = [Fr(0)] * s
    for j, n in enumerate(seq):
        for l in range(n):
            col = 0 if l == 0 else idx[(j, l)]
            b[col] += w[j] * Fr(1, n)
    return A, b, stages

def read_method(path, dps=90):
    mpmath.mp.dps = dps
    entries_a, entries_b = [], []
    s = 0
    for line in open(path):
        line = line.strip()
        if not line or line.startswith('#'):
            continue
        t = line.split()
        if t[0] == 'a':
            i, j = int(t[1]), int(t[2]); entries_a.append((i, j, mpmath.mpf(t[3]))); s = max(s, i)
        elif t[0] == 'b':
            i = int(t[1]); entries_b.append((i, mpmath.mpf(t[2]))); s = max(s, i)
    A = [[mpmath.mpf(0)] * s for _ in range(s)]
    b = [mpmath.mpf(0)] * s
    for i, j, v in entries_a:
        A[i - 1][j - 1] = v
    for i, v in entries_b:
        b[i - 1] = v
    return A, b

# ---------------------------------------------------------------- schedules
def deps(A, F, thresh=None):
    s = len(A)
    d = []
    for i in range(s):
        if thresh is None:
            d.append([k for k in range(i) if not F.iszero(A[i][k])])
        else:
            d.append([k for k in range(i) if abs(A[i][k]) > thresh])
    return d

def levels(dep):
    lev = []
    for i, ds in enumerate(dep):
        lev.append(0 if not ds else 1 + max(lev[k] for k in ds))
    return lev

def check_schedule(dep, g):
    return all(g[k] < g[i] for i, ds in enumerate(dep) for k in ds) and g[0] == 0

def random_schedule(dep, D, rng):
    s = len(dep)
    succ = [[] for _ in range(s)]
    for i, ds in enumerate(dep):
        for k in ds:
            succ[k].append(i)
    tail = [0] * s           # longest chain after i (number of later stages on a chain)
    for i in reversed(range(s)):
        tail[i] = 0 if not succ[i] else 1 + max(tail[m] for m in succ[i])
    g = [0] * s
    for i in range(s):
        lo = 0 if not dep[i] else 1 + max(g[k] for k in dep[i])
        hi = D - 1 - tail[i]
        if i == 0:
            g[i] = 0; continue
        if dep[i] == [] :
            lo = 1 if lo == 0 else lo   # keep stage 1 alone at step 0
        assert lo <= hi, (i, lo, hi)
        g[i] = rng.randint(lo, hi)
    return g

# ---------------------------------------------------------------- words, spaces, profiles
def word_data(A, b, kmax, F, rows=False):
    """Columns w1 with |w| <= kmax and their polynomials (padded to degree kmax), grouped by length.
    If rows: rows b u and row polynomials instead."""
    s = len(A)
    one = [F.one()] * s
    c = [sum(A[i]) for i in range(s)]
    def Acol(x):
        return [sum((A[i][k] * x[k] for k in range(i)), F.zero()) for i in range(s)]
    def Ccol(x):
        return [c[i] * x[i] for i in range(s)]
    def rowA(y):
        return [sum((y[i] * A[i][k] for i in range(k + 1, s)), F.zero()) for k in range(s)]
    out = {0: [((one if not rows else list(b)), [Fr(1)])]}
    for L in range(1, kmax + 1):
        out[L] = []
        for vec, P in out[L - 1]:
            if not rows:
                out[L].append((Acol(vec), pJ(P)))
                out[L].append((Ccol(vec), pt(P)))
            else:
                out[L].append((rowA(vec), pJstar(P)))
                out[L].append((Ccol(vec), pt(P)))
    return out

def to_field(P, F):
    if F.exact:
        return [Fr(x) for x in P]
    return [mpmath.mpf(x.numerator) / x.denominator if isinstance(x, Fr) else mpmath.mpf(x) for x in P]

def space_profile(vecs, polys, g, D, F, rows=False):
    """vecs: stage vectors; polys: polynomial coefficient vectors (same length).  Combined space W = span of
    (vec | poly).  Returns dict with:
      dimE[j] = dim(X cap V_j) for j = 0..D  (X = projection to stages; for rows: dim(X cap R_{<=j-1})...)
      dimF[j] = same for the residual space (poly part 0)
      Abasis[j] = polynomial parts spanning A_j (columns only)
    For rows (rows=True) the filtration is by 'vanishing at steps > m'; index m = -1..D-1 stored at m+1."""
    s = len(vecs[0]); npoly = len(polys[0])
    comb = [list(v) + to_field(P, F) for v, P in zip(vecs, polys)]
    stage_by_step = sorted(range(s), key=lambda i: (g[i], i))
    if rows:
        stage_by_step = sorted(range(s), key=lambda i: (-g[i], i))
    polyidx = list(range(s, s + npoly))
    ech1 = echelon(comb, stage_by_step + polyidx, F)        # for X cap V_j
    ech2 = echelon(comb, polyidx + stage_by_step, F)        # for residual cap V_j
    res = {'dimX': {}, 'dimR': {}, 'Abasis': {}}
    if not rows:
        for j in range(D + 1):
            # stages of step < j come first in the order: count = number of stages with g < j
            m = sum(1 for i in range(s) if g[i] < j)
            sel = [v for pos, v in ech1 if pos >= m]
            res['dimX'][j] = sum(1 for pos, v in ech1 if pos >= m and pos < s)
            res['Abasis'][j] = [v[s:] for v in sel]
            res['dimR'][j] = sum(1 for pos, v in ech2 if pos >= npoly + m and pos < npoly + s)
    else:
        for mstep in range(-1, D):
            m = sum(1 for i in range(s) if g[i] > mstep)   # stages of step > mstep come first
            res['dimX'][mstep] = sum(1 for pos, v in ech1 if pos >= m and pos < s)
            res['dimR'][mstep] = sum(1 for pos, v in ech2 if pos >= npoly + m and pos < npoly + s)
    return res

def column_profiles(A, b, g, D, kmax, F):
    wd = word_data(A, b, kmax, F)
    prof = {}
    for k in range(kmax + 1):
        vecs, polys = [], []
        for L in range(k + 1):
            for v, P in wd[L]:
                vecs.append(v); polys.append(pad(P, kmax + 1))
        prof[k] = space_profile(vecs, polys, g, D, F)
    return prof

def row_profiles(A, b, g, D, kmax, F):
    wd = word_data(A, b, kmax, F, rows=True)
    prof = {}
    for k in range(kmax + 1):
        vecs, polys = [], []
        for L in range(k + 1):
            for v, P in wd[L]:
                vecs.append(v); polys.append(pad(P, kmax + 1))
        prof[k] = space_profile(vecs, polys, g, D, F, rows=True)
    return prof

def gk(prof, k, j):
    return prof[k]['dimX'][j] - prof[k]['dimR'][j]

def pivE(prof, k, l):
    return prof[k]['dimX'][l] - prof[k]['dimX'][l + 1]

def pivF(prof, k, l):
    return prof[k]['dimR'][l] - prof[k]['dimR'][l + 1]
