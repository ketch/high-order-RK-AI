"""core.py: closure model of realization/h1/NOTES.md Section 4 (and h1_lemmaIprime/NOTES.md Section 1), written from scratch
for check A of h1_lemmaIprime.  No code of the author or of earlier checkers is imported.

Spaces: W is given by integer (or rational) coefficient rows, row = coefficients of t^1, t^2, ... (as in ../h1_b/ex/).
W1 = Q_1(W) = W + JW + tW (J = integral from 0, t = multiplication by t).  W1 is stored in reduced row echelon form over Q,
so the coordinates of u in W1 are the entries of u at the pivot columns.  A functional phi on W1 is the vector of its values
on the RREF basis.  CW, CJ, CT (x by m) have as rows the coordinates of w_j, J w_j, t w_j; then R phi = CW phi,
S phi = CJ phi, T phi = CT phi.

Two arithmetics: exact over Q (Fractions; nodes from a given finite set) and modulo a prime p (numpy int64; all nodes of F_p).
"""
from fractions import Fraction as Fr
import numpy as np
import random

# ---------------------------------------------------------------- polynomials over Q (list index = degree)
def J(u):  return [Fr(0)] + [Fr(a) / (j + 1) for j, a in enumerate(u)]
def T(u):  return [Fr(0)] + [Fr(a) for a in u]
def pad(u, D): return list(u) + [Fr(0)] * (D - len(u))

def rref_q(rows):
    """RREF over Q of a list of rows; returns (nonzero rows, pivot columns)"""
    A = [[Fr(a) for a in r] for r in rows]; piv = []; r = 0
    if not A: return [], []
    ncol = len(A[0])
    for j in range(ncol):
        k = next((i for i in range(r, len(A)) if A[i][j] != 0), None)
        if k is None: continue
        A[r], A[k] = A[k], A[r]
        inv = 1 / A[r][j]; A[r] = [a * inv for a in A[r]]
        for i in range(len(A)):
            if i != r and A[i][j] != 0:
                f = A[i][j]; A[i] = [a - f * b for a, b in zip(A[i], A[r])]
        piv.append(j); r += 1
        if r == len(A): break
    return A[:r], piv

def null_q(A, n):
    """basis (list of vectors) of the null space of the matrix A (list of rows) with n columns, over Q"""
    R, piv = rref_q(A) if A else ([], [])
    free = [j for j in range(n) if j not in piv]; out = []
    for f in free:
        v = [Fr(0)] * n; v[f] = Fr(1)
        for i, pj in enumerate(piv): v[pj] = -R[i][f]
        out.append(v)
    return out

def rank_q(A): return len(rref_q(A)[0]) if A else 0

class Space:
    """W from coefficient rows (t^1, t^2, ...).  Exact invariants x, b, CW, CJ, CT over Q."""
    def __init__(self, rows):
        rows = [[Fr(0)] + [Fr(a) for a in r] for r in rows]        # index = degree
        D = max(len(r) for r in rows) + 1
        Wr, _ = rref_q([pad(r, D) for r in rows])
        self.W = Wr; self.x = len(Wr); self.D = D
        gens = [pad(w, D) for w in Wr] + [pad(J(w)[:D], D) for w in Wr] + [pad(T(w)[:D], D) for w in Wr]
        for w in Wr: assert w[-1] == 0                                  # room for J, t
        B, piv = rref_q(gens); self.B = B; self.piv = piv; self.m = len(B); self.b = self.m - self.x
        co = lambda u: [u[j] for j in piv]
        self.CW = [co(pad(w, D)) for w in Wr]; self.CJ = [co(pad(J(w)[:D], D)) for w in Wr]; self.CT = [co(pad(T(w)[:D], D)) for w in Wr]
        # check coordinates: sum co_i B_i = u
        for w in Wr:
            for u in (pad(w, D), pad(J(w)[:D], D), pad(T(w)[:D], D)):
                c = co(u); assert all(sum(c[i] * self.B[i][d] for i in range(self.m)) == u[d] for d in range(D))
        self.o = min(next(d for d in range(D) if w[d] != 0) for w in Wr)  # lowest order in W
        self.f0 = [Bi[self.o] for Bi in B]                               # coefficient of t^o, on the basis of W1
    def has_monomial(self):
        """W contains some t^a: t^a in W iff the a-th unit vector is in the row space"""
        for a in range(1, self.D):
            e = [Fr(0)] * self.D; e[a] = Fr(1)
            if rank_q(self.W + [e]) == self.x: return True
        return False
    def dim_WJW(self): return rank_q(self.CW + self.CJ)
    def dim_WtW(self): return rank_q(self.CW + self.CT)

# ---------------------------------------------------------------- arithmetic modulo p (numpy)
def red(q, p):
    q = Fr(q)
    if q.denominator % p == 0: raise ZeroDivisionError('bad prime')
    return (q.numerator % p) * pow(q.denominator % p, p - 2, p) % p

def rref_p(A, p):
    A = np.array(A, dtype=np.int64) % p
    if A.size == 0: return A.reshape(0, A.shape[1] if A.ndim == 2 else 0), []
    r = 0; piv = []; rows, cols = A.shape
    for j in range(cols):
        if r == rows: break
        nz = np.nonzero(A[r:, j])[0]
        if len(nz) == 0: continue
        k = r + nz[0]
        if k != r: A[[r, k]] = A[[k, r]]
        A[r] = (A[r] * pow(int(A[r, j]), p - 2, p)) % p
        col = A[:, j].copy(); col[r] = 0
        A = (A - np.outer(col, A[r])) % p
        piv.append(j); r += 1
    return A[:r], piv

def rank_p(A, p):
    A = np.asarray(A)
    if A.size == 0: return 0
    return len(rref_p(A, p)[1])

def null_p(A, p, n=None):
    """columns: basis of the null space"""
    A = np.asarray(A, dtype=np.int64)
    if n is None: n = A.shape[1]
    if A.size == 0: return np.eye(n, dtype=np.int64)
    R, piv = rref_p(A, p)
    free = [j for j in range(n) if j not in piv]
    N = np.zeros((n, len(free)), dtype=np.int64)
    for t, f in enumerate(free):
        N[f, t] = 1
        for i, pj in enumerate(piv): N[pj, t] = (-R[i, f]) % p
    return N

def colspace_p(M, p):
    """basis (columns) of the column space"""
    M = np.asarray(M, dtype=np.int64)
    if M.size == 0 or M.shape[1] == 0: return np.zeros((M.shape[0], 0), dtype=np.int64)
    R, piv = rref_p(M.T, p)
    return R.T.copy()

def intersect_p(A, B, p):
    """basis (columns) of colspace(A) cap colspace(B)"""
    if A.shape[1] == 0 or B.shape[1] == 0: return np.zeros((A.shape[0], 0), dtype=np.int64)
    N = null_p(np.hstack([A, (-B) % p]), p)
    return colspace_p((A @ N[:A.shape[1]]) % p, p)

class ModSpace:
    """the data of a Space modulo p.  good: x and b and the needed ranks are preserved (checked by the caller)"""
    def __init__(self, S, p):
        self.S = S; self.p = p; self.x = S.x; self.m = S.m; self.b = S.b
        self.CW = np.array([[red(a, p) for a in r] for r in S.CW], dtype=np.int64).reshape(S.x, S.m)
        self.CJ = np.array([[red(a, p) for a in r] for r in S.CJ], dtype=np.int64).reshape(S.x, S.m)
        self.CT = np.array([[red(a, p) for a in r] for r in S.CT], dtype=np.int64).reshape(S.x, S.m)
        self.f0 = np.array([red(a, p) for a in S.f0], dtype=np.int64)
        # good prime: rank of (CW;CJ;CT) = m (functionals on W1 are determined by R, S, T), rank CW = x
        self.good = rank_p(np.vstack([self.CW, self.CJ, self.CT]), p) == self.m and rank_p(self.CW, p) == self.x \
            and rank_p(self.CJ, p) == self.x and rank_p(np.vstack([self.CW, self.CJ]), p) == S.dim_WJW() \
            and rank_p(np.vstack([self.CW, self.CT]), p) == S.dim_WtW()
    # --- basic spaces (columns)
    def K(self): return null_p(self.CW, self.p, self.m)
    def Lam(self): return null_p(self.CJ, self.p, self.m)
    def E(self, c): return null_p((self.CT - c * self.CW) % self.p, self.p, self.m)
    def L(self, c): return null_p(np.vstack([self.CJ, (self.CT - c * self.CW) % self.p]), self.p, self.m)
    def H(self): return null_p(np.vstack([self.CW, self.CT]), self.p, self.m)
    def stage(self, c, M, relax_c=False):
        """stage functionals at node c with history in colspace(M): returns null space basis of (f, y), f = first m rows.
        relax_c: drop condition (c) (history in G_c): used only as a negative control."""
        p = self.p; m = self.m; x = self.x; i = M.shape[1]
        top = np.hstack([(self.CT - c * self.CW) % p, np.zeros((x, i), dtype=np.int64)])
        mid = np.hstack([self.CJ, (-(self.CW @ M)) % p])
        blocks = [top, mid]
        if not relax_c and i:
            blocks.append(np.hstack([np.zeros((x, m), dtype=np.int64), ((self.CJ + self.CT - c * self.CW) @ M) % p]))
        return null_p(np.vstack(blocks) % p, p, m + i)
    def N(self, c):
        """N_c = {f in E_c : S f in R(L_c)} (= stage functionals with history in L_c, f-part)"""
        Lc = self.L(c)
        if Lc.shape[1] == 0: return Lc
        Nn = self.stage(c, Lc, relax_c=True)       # history in L_c is automatically in G_c (S l = 0, T l = c R l)
        return colspace_p(Nn[:self.m], self.p)
    def closure(self, nodes=None, relax_c=False, maxlev=50):
        p = self.p; m = self.m
        nodes = range(p) if nodes is None else nodes
        S = np.zeros((m, 0), dtype=np.int64); levels = []
        for lev in range(maxlev):
            new = [S]
            for c in nodes:
                Nn = self.stage(c, S, relax_c)
                if Nn.shape[1]: new.append(Nn[:m] % p)
            S2 = colspace_p(np.hstack(new), p)
            if S2.shape[1] == S.shape[1]: break
            S = S2; levels.append(S.shape[1])
            if S.shape[1] == m: break
        return S, levels

# ---------------------------------------------------------------- spaces given modulo p directly (for restricted states W(i))
class PolySpaceP:
    """W given by polynomial rows modulo p (index = degree, entry 0 must be 0).  Same interface as ModSpace."""
    def __init__(self, rows, p):
        self.p = p
        rows = np.array(rows, dtype=np.int64) % p
        D = rows.shape[1] + 1
        rows = np.hstack([rows, np.zeros((rows.shape[0], 1), dtype=np.int64)])
        Wr, _ = rref_p(rows, p); self.W = Wr; self.x = Wr.shape[0]; self.D = D
        assert D < p, 'degree too large for J modulo p'
        assert not np.any(Wr[:, 0]) and not np.any(Wr[:, -1])
        invs = np.array([pow(j + 1, p - 2, p) for j in range(D)], dtype=np.int64)
        JW = np.zeros_like(Wr); JW[:, 1:] = (Wr[:, :-1] * invs[:-1]) % p
        TW = np.zeros_like(Wr); TW[:, 1:] = Wr[:, :-1]
        B, piv = rref_p(np.vstack([Wr, JW, TW]), p); self.B = B; self.piv = piv; self.m = B.shape[0]; self.b = self.m - self.x
        self.CW = Wr[:, piv] % p; self.CJ = JW[:, piv] % p; self.CT = TW[:, piv] % p
        self.o = int(min(np.nonzero(w)[0][0] for w in Wr)) if self.x else None
        self.f0 = B[:, self.o] % p if self.x else None
        self.good = True
    def has_monomial(self):
        for a in range(1, self.D):
            e = np.zeros((1, self.D), dtype=np.int64); e[0, a] = 1
            if rank_p(np.vstack([self.W, e]), self.p) == self.x: return True
        return False
for nm in ('K', 'Lam', 'E', 'L', 'H', 'stage', 'N', 'closure'):
    setattr(PolySpaceP, nm, getattr(ModSpace, nm))

def polys_mod_p(S, p):
    """the RREF basis of W (over Q) reduced modulo p, as polynomial rows (index = degree)"""
    return np.array([[red(a, p) for a in w] for w in S.W], dtype=np.int64)
