"""Check A of realization/rkn/order8/NOTES.md: own implementation (not a copy of the project's code) of the spaces of
realization/rkn/NOTES.md Section 3.1 for a given explicit RKN method (A = abar, c, d = y' weights, b = y weights),
exact in Fractions, or in 60-digit mpmath for stored numerical methods.

Words are strings over {'A', 'C'}, deg A = 2, deg C = 1.  Column of a word: w applied to 1 (rightmost letter first).
Row of a word: d u or b u (leftmost letter first).
  E_l    = span{w 1 : deg w <= l}
  F_l    = span{u nu_j 1 : deg u + j + 2 <= l},  nu_j 1 = A c^j - c^(j+2)/((j+1)(j+2))
  Ehat_k = span{d u : deg u <= k} + span{b u : deg u <= k-1}
  Fhat_k = span{rho_j u : j + 2 + deg u <= k} + span{bhat u : 1 + deg u <= k},
           rho_j = d C^j A - d p_j(C), p_j(t) = [(1-t) - (1-t^(j+2))/(j+2)]/(j+1), bhat = b - d(I-C).
Also the "formal kernel" versions F'_l, Fhat'_k (combinations of words whose polynomials cancel), as a cross-check of
the claim that F_l (Fhat_k) is exactly the set of columns (rows) of E_l (Ehat_k) with polynomial 0."""
from fractions import Fraction as Fr
import itertools
import mpmath as mp

mp.mp.dps = 60


# ---------------------------------------------------------------- methods
class Method:
    def __init__(self, path, exact=None):
        rows = []
        for line in open(path):
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            rows.append(line.split())
        n = max(int(r[1]) for r in rows if r[0] == 'c')
        vals = [r[-1] for r in rows]
        if exact is None:
            exact = all(('.' not in v and 'e' not in v.lower()) for v in vals)
        self.exact = exact
        conv = (lambda s: Fr(s)) if exact else (lambda s: mp.mpf(s))
        zero = Fr(0) if exact else mp.mpf(0)
        self.n = n
        self.A = [[zero] * n for _ in range(n)]
        self.c = [zero] * n
        self.d = [zero] * n
        self.b = [zero] * n
        for r in rows:
            if r[0] == 'a':
                i, j = int(r[1]), int(r[2])
                assert j < i, 'not strictly lower triangular'
                self.A[i - 1][j - 1] = conv(r[3])
            elif r[0] in ('c', 'd', 'b'):
                getattr(self, r[0])[int(r[1]) - 1] = conv(r[2])
        self.zero = zero
        self.one = Fr(1) if exact else mp.mpf(1)
        self.path = path

    @classmethod
    def from_arrays(cls, A, c, d, b):
        m = cls.__new__(cls)
        m.n = len(c)
        m.A = [list(r) for r in A]
        m.c, m.d, m.b = list(c), list(d), list(b)
        m.exact = True
        m.zero, m.one = Fr(0), Fr(1)
        m.path = '(constructed)'
        return m

    # matrix actions
    def Acol(self, v):
        return [sum((self.A[i][j] * v[j] for j in range(i)), self.zero) for i in range(self.n)]

    def Ccol(self, v):
        return [self.c[i] * v[i] for i in range(self.n)]

    def rowA(self, r):
        return [sum((r[i] * self.A[i][j] for i in range(j + 1, self.n)), self.zero) for j in range(self.n)]

    def rowC(self, r):
        return [r[i] * self.c[i] for i in range(self.n)]

    def col(self, w, v=None):
        v = [self.one] * self.n if v is None else list(v)
        for ch in reversed(w):
            v = self.Acol(v) if ch == 'A' else self.Ccol(v)
        return v

    def row(self, r, u):
        r = list(r)
        for ch in u:
            r = self.rowA(r) if ch == 'A' else self.rowC(r)
        return r

    def bhat(self):
        return [self.b[i] - self.d[i] * (1 - self.c[i]) for i in range(self.n)]

    def nu(self, j):
        Acj = self.Acol([ci ** j for ci in self.c])
        return [Acj[i] - self.c[i] ** (j + 2) / ((j + 1) * (j + 2)) for i in range(self.n)]

    def pj(self, j, t):
        return ((1 - t) - (1 - t ** (j + 2)) / (j + 2)) / (j + 1)

    def rho(self, j):
        dCjA = self.rowA([self.d[i] * self.c[i] ** j for i in range(self.n)])
        return [dCjA[k] - self.d[k] * self.pj(j, self.c[k]) for k in range(self.n)]


# ---------------------------------------------------------------- words and polynomials
def deg(w):
    return 2 * w.count('A') + w.count('C')


def words_upto(L):
    out = ['']
    frontier = ['']
    while frontier:
        new = []
        for w in frontier:
            for ch in 'AC':
                x = w + ch
                if deg(x) <= L:
                    new.append(x)
        out += new
        frontier = new
    return out


def padd(P, Q):
    m = max(len(P), len(Q))
    return [(P[i] if i < len(P) else 0) + (Q[i] if i < len(Q) else 0) for i in range(m)]


def pscale(P, s):
    return [s * x for x in P]


def ptimes_t(P):
    return [Fr(0)] + list(P)


def pint0(P):           # J P = int_0^t P
    return [Fr(0)] + [Fr(x) / (i + 1) for i, x in enumerate(P)]


def peval(P, t):
    return sum(x * t ** i for i, x in enumerate(P))


def pJstar(P):          # J* P = int_t^1 P
    I = pint0(P)
    return padd([peval(I, Fr(1))], pscale(I, -1))


def pmean(P):           # <P> = int_0^1 P
    return peval(pint0(P), Fr(1))


def Qcol(w):            # Q_w = w(J^2, t) 1
    P = [Fr(1)]
    for ch in reversed(w):
        P = pint0(pint0(P)) if ch == 'A' else ptimes_t(P)
    return P


def omega_row(start, u):  # start: 'd' (polynomial 1) or 'b' (polynomial 1-t); letters from the left
    P = [Fr(1)] if start == 'd' else [Fr(1), Fr(-1)]
    for ch in u:
        P = pJstar(pJstar(P)) if ch == 'A' else ptimes_t(P)
    return P


# ---------------------------------------------------------------- linear algebra
TOL_ZERO = mp.mpf(10) ** (-12)    # numerical methods: refined to residual ~1e-30, but only ~1e-15 from an exact point
TOL_RANK = mp.mpf(10) ** (-12)
TOL_DEFECT = mp.mpf(10) ** (-20)


def is_zero(x, exact, tol=None):
    return x == 0 if exact else abs(x) < (TOL_ZERO if tol is None else tol)


def rank(vecs, exact, report=None):
    vecs = [list(v) for v in vecs]
    if not vecs:
        return 0
    if exact:
        M = [list(v) for v in vecs]
        r = 0
        ncol = len(M[0])
        for col in range(ncol):
            piv = next((i for i in range(r, len(M)) if M[i][col] != 0), None)
            if piv is None:
                continue
            M[r], M[piv] = M[piv], M[r]
            for i in range(len(M)):
                if i != r and M[i][col] != 0:
                    f = M[i][col] / M[r][col]
                    M[i] = [a - f * b for a, b in zip(M[i], M[r])]
            r += 1
        return r
    # numerical: singular values, normalized rows; gap report
    rows = []
    for v in vecs:
        nv = mp.sqrt(sum(x * x for x in v))
        if nv > TOL_ZERO:          # a vector of norm < TOL_ZERO counts as 0
            rows.append([x / nv for x in v])
    if not rows:
        return 0
    S = mp.svd_r(mp.matrix(rows), compute_uv=False)
    s = sorted([abs(S[i]) for i in range(len(S))], reverse=True)
    tol = TOL_RANK
    r = sum(1 for x in s if x > tol)
    if report is not None:
        kept = s[r - 1] if r > 0 else None
        dropped = s[r] if r < len(s) else None
        report.append((kept, dropped))
    return r


def in_span(v, vecs, exact):
    return rank(list(vecs) + [v], exact) == rank(vecs, exact)


def nullspace_exact(M):
    """rational nullspace of the matrix M (list of rows) acting on column vectors"""
    import sympy as sp
    Ms = sp.Matrix(M)
    return [[Fr(int(sp.fraction(x)[0]), int(sp.fraction(x)[1])) for x in v] for v in Ms.nullspace()]


# ---------------------------------------------------------------- spaces
def E(m, l):
    return [m.col(w) for w in words_upto(l)]


def F(m, l):
    out = []
    for j in range(0, l - 1):
        for u in words_upto(l - j - 2):
            out.append(m.col(u, m.nu(j)))
    return out


def Ehat(m, k):
    out = [m.row(m.d, u) for u in words_upto(k)]
    if k >= 1:
        out += [m.row(m.b, u) for u in words_upto(k - 1)]
    return out


def Fhat(m, k):
    out = []
    for j in range(0, k - 1):
        for u in words_upto(k - j - 2):
            out.append(m.row(m.rho(j), u))
    bh = m.bhat()
    if k >= 1:
        for u in words_upto(k - 1):
            out.append(m.row(bh, u))
    return out


def Fformal(m, l):
    """columns sum alpha_w w1 (deg w <= l) with sum alpha_w Q_w = 0 (exact methods only)"""
    ws = words_upto(l)
    Qs = [Qcol(w) for w in ws]
    L = max(len(Q) for Q in Qs)
    Mrows = [[(Qs[i][r] if r < len(Qs[i]) else 0) for i in range(len(ws))] for r in range(L)]
    out = []
    for alpha in nullspace_exact(Mrows):
        v = [Fr(0)] * m.n
        for a, w in zip(alpha, ws):
            if a != 0:
                cw = m.col(w)
                v = [x + a * y for x, y in zip(v, cw)]
        out.append(v)
    return out


def Fhatformal(m, k):
    items = [('d', u) for u in words_upto(k)] + ([('b', u) for u in words_upto(k - 1)] if k >= 1 else [])
    Ps = [omega_row(s, u) for s, u in items]
    L = max(len(P) for P in Ps)
    Mrows = [[(Ps[i][r] if r < len(Ps[i]) else 0) for i in range(len(items))] for r in range(L)]
    out = []
    for alpha in nullspace_exact(Mrows):
        v = [Fr(0)] * m.n
        for a, (s, u) in zip(alpha, items):
            if a != 0:
                rw = m.row(m.d if s == 'd' else m.b, u)
                v = [x + a * y for x, y in zip(v, rw)]
        out.append(v)
    return out


def tof(m, x):
    return x if m.exact else mp.mpf(x.numerator) / x.denominator


def order_defects(m, p):
    """linear order conditions: d w1 - <Q_w> (deg w <= p-1) and b w1 - <(1-t) Q_w> (deg w <= p-2); returns list of
    (kind, word, defect) with nonzero defect"""
    bad = []
    for w in words_upto(p - 1):
        Q = Qcol(w)
        cw = m.col(w)
        dv = sum((m.d[i] * cw[i] for i in range(m.n)), m.zero) - tof(m, pmean(Q))
        if not is_zero(dv, m.exact, TOL_DEFECT):
            bad.append(('d', w, dv))
        if deg(w) <= p - 2:
            bv = sum((m.b[i] * cw[i] for i in range(m.n)), m.zero) - tof(m, pmean(padd(Q, pscale(ptimes_t(Q), -1))))
            if not is_zero(bv, m.exact, TOL_DEFECT):
                bad.append(('b', w, bv))
    return bad
