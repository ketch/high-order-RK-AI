"""Checker B of realization/h1/NOTES.md: own code for Lemma I, the levels S_1, S_2 and the closure.

Spaces W are given over Q by an integer basis (rows = coefficient vectors on t^1..t^(k+1); degree <= k).
W1 = Q_1(W) = W + JW + tW. x = dim W, b = dim Q_1(W) - x (computed exactly over Q).
Modulo a prime p (all nodes c in F_p):
  R f = f|W, S f = f(J.)|W, T f = f(t.)|W on functionals f of W1,
  Lambda = ker S, E_c = ker(T - cR), L_c = Lambda cap E_c, N_c = {f in E_c: Sf in R(L_c)},
  Lemma I holds iff R is injective on the (external) direct sum of the N_c: rank(R [N_c1 ... N_cm]) = sum dim N_c.
  closure: S_0 = 0, S_(r+1) = S_r + {f in E_c: Sf = Rg, g in S_r cap G_c}, G_c = ker(S + T - cR).
Written independently of ../../h1/*.py.
"""
import numpy as np
from fractions import Fraction
from math import factorial

# ---------------------------------------------------------------- exact (Q) helpers
def rref_q(M):
    M = [[Fraction(v) for v in row] for row in M]
    piv = []; r = 0
    if not M: return M, piv
    ncol = len(M[0])
    for c in range(ncol):
        i = next((i for i in range(r, len(M)) if M[i][c] != 0), None)
        if i is None: continue
        M[r], M[i] = M[i], M[r]
        iv = 1 / M[r][c]; M[r] = [v * iv for v in M[r]]
        for i2 in range(len(M)):
            if i2 != r and M[i2][c] != 0:
                f = M[i2][c]; M[i2] = [a - f * bb for a, bb in zip(M[i2], M[r])]
        piv.append(c); r += 1
        if r == len(M): break
    return M[:r], piv

def rank_q(M): return len(rref_q(M)[1]) if M else 0

def null_q(M, n):
    """basis (list of vectors of length n) of {v: M v = 0}"""
    if not M: return [[Fraction(int(i == j)) for i in range(n)] for j in range(n)]
    R, piv = rref_q(M)
    out = []
    for j in range(n):
        if j in piv: continue
        v = [Fraction(0)] * n; v[j] = Fraction(1)
        for i, pc in enumerate(piv): v[pc] = -R[i][j]
        out.append(v)
    return out

def integerize(v):
    from math import lcm, gcd
    den = 1
    for a in v: den = lcm(den, Fraction(a).denominator)
    w = [int(Fraction(a) * den) for a in v]
    g = 0
    for a in w: g = gcd(g, a)
    return [a // g for a in w] if g else w

def J_q(v):  # v: coefficients on t^1..t^D (index m <-> t^(m+1)); returns length D (top must be 0)
    D = len(v); out = [Fraction(0)] * D
    for m in range(D - 1): out[m + 1] = Fraction(v[m]) / (m + 2)
    assert v[D - 1] == 0
    return out

def t_q(v):
    D = len(v); out = [Fraction(0)] * D
    for m in range(D - 1): out[m + 1] = Fraction(v[m])
    assert v[D - 1] == 0
    return out

def space_from_functionals(funcs, k):
    """W = common kernel in V_k (coords t^1..t^k) of integer/rational functionals (length k).
    Returns integer basis rows of length k+1 (coords t^1..t^(k+1))."""
    N = null_q(funcs, k)
    return [integerize(v) + [0] for v in N]

def invariants_q(W):
    """x, b = dim Q_1(W) - x, has_monomial, H_J (W + JW = Q_1(W)), dim(W+tW)-x; exact over Q"""
    x = rank_q(W)
    JW = [J_q(w) for w in W]; tW = [t_q(w) for w in W]
    q1 = rank_q(W + JW + tW)
    wj = rank_q(W + JW)
    wt = rank_q(W + tW)
    D = len(W[0]) if W else 0
    mono = False
    for a in range(D):
        e = [0] * D; e[a] = 1
        if rank_q(W + [e]) == x: mono = True; break
    return dict(x=x, b=q1 - x, mono=mono, HJ=(wj == q1), wt=wt - x)

def I_func(j, xi, k):
    """f -> (J^j f)(xi) for j >= 0, f^(-j)(xi) for j < 0, on t^1..t^k: t^n -> n!/(n+j)! xi^(n+j)"""
    out = []
    for n in range(1, k + 1):
        if n + j < 0: out.append(Fraction(0)); continue
        out.append(Fraction(factorial(n), factorial(n + j)) * Fraction(xi) ** (n + j))
    return out

def chain_space(k, chains, r=0):
    """chains (xi, j0, L): level-k rows I_j(xi), j0 <= j <= j0+L; plus coefficient rows t^1..t^r"""
    funcs = [I_func(j, xi, k) for xi, j0, L in chains for j in range(j0, j0 + L + 1)]
    funcs += [[Fraction(int(n == l)) for n in range(1, k + 1)] for l in range(1, r + 1)]
    return space_from_functionals(funcs, k)

# ---------------------------------------------------------------- mod p
def rref_p(M, p):
    M = np.array(M, dtype=np.int64) % p
    if M.ndim != 2 or M.shape[0] == 0: return M.reshape(0, M.shape[-1] if M.ndim == 2 else 0), []
    rows, cols = M.shape; r = 0; piv = []
    for c in range(cols):
        if r == rows: break
        nz = np.nonzero(M[r:, c])[0]
        if len(nz) == 0: continue
        i = r + nz[0]
        if i != r: M[[r, i]] = M[[i, r]]
        M[r] = (M[r] * pow(int(M[r, c]), p - 2, p)) % p
        col = M[:, c].copy(); col[r] = 0
        nzr = np.nonzero(col)[0]
        if len(nzr): M[nzr] = (M[nzr] - np.outer(col[nzr], M[r])) % p
        piv.append(c); r += 1
    return M[:r], piv

def rank_p(M, p):
    M = np.asarray(M)
    if M.size == 0: return 0
    return len(rref_p(M, p)[1])

def null_p(M, p, n):
    """columns: basis of {v in F_p^n: M v = 0}"""
    M = np.asarray(M, dtype=np.int64)
    if M.size == 0: return np.eye(n, dtype=np.int64)
    R, piv = rref_p(M, p)
    free = [j for j in range(n) if j not in piv]
    N = np.zeros((n, len(free)), dtype=np.int64)
    for kk, j in enumerate(free):
        N[j, kk] = 1
        for i, pc in enumerate(piv): N[pc, kk] = (-R[i, j]) % p
    return N

def colbasis_p(M, p):
    """columns: a basis of the column space of M"""
    M = np.asarray(M, dtype=np.int64)
    if M.size == 0 or M.shape[1] == 0: return np.zeros((M.shape[0], 0), dtype=np.int64)
    R, piv = rref_p(M.T, p)
    return R.T.copy()

class ModSpace:
    def __init__(self, W, p):
        """W: integer rows (x x D). Builds W1 = Q_1(W) mod p and the matrices MW, MJ, Mt (x x n)."""
        self.p = p
        W = np.array([[int(a) % p for a in row] for row in W], dtype=np.int64)
        D = W.shape[1]
        Jm = np.zeros((D, D), dtype=np.int64); Tm = np.zeros((D, D), dtype=np.int64)
        for m in range(D - 1):
            Jm[m, m + 1] = pow(m + 2, p - 2, p); Tm[m, m + 1] = 1
        assert np.all(W[:, D - 1] == 0)
        JW = (W @ Jm) % p; tW = (W @ Tm) % p
        B, pv = rref_p(np.vstack([W, JW, tW]), p)
        self.x = rank_p(W, p); self.n = B.shape[0]; self.b = self.n - self.x
        self.MW = W[:, pv] % p; self.MJ = JW[:, pv] % p; self.Mt = tW[:, pv] % p
        # coords are exact since B is in RREF with identity on pivot columns
        assert np.array_equal((self.MW @ B) % p, W) and np.array_equal((self.MJ @ B) % p, JW)
        self.Lam = null_p(self.MJ, p, self.n)

    def Ec(self, c): return (self.Mt - c * self.MW) % self.p

    def Lc(self, c):
        p = self.p
        P = (self.Ec(c) @ self.Lam) % p
        z = null_p(P, p, self.Lam.shape[1])
        return (self.Lam @ z) % p

    def stage_funcs(self, c, G):
        """f in E_c with S f = R g for some g in span(columns of G); returns basis columns"""
        p, n = self.p, self.n
        m = G.shape[1]
        top = np.hstack([self.Ec(c), np.zeros((self.x, m), dtype=np.int64)])
        bot = np.hstack([self.MJ, (-(self.MW @ G)) % p])
        Nn = null_p(np.vstack([top, bot]) % p, p, n + m)
        return colbasis_p(Nn[:n, :], p)

    def levels12(self):
        """dict c -> (L_c basis, N_c basis) for the nodes with L_c != 0"""
        out = {}
        for c in range(self.p):
            L = self.Lc(c)
            if L.shape[1] == 0: continue
            out[c] = (L, self.stage_funcs(c, L))
        return out

    def lemmaI(self):
        lv = self.levels12()
        if not lv: return True, 0, 0, lv
        Ns = np.hstack([N for (L, N) in lv.values()])
        tot = Ns.shape[1]
        rk = rank_p((self.MW @ Ns) % self.p, self.p)
        return rk == tot, tot, rk, lv

    def closure(self, maxit=50):
        p, n = self.p, self.n
        S = np.zeros((n, 0), dtype=np.int64); dims = []
        for it in range(maxit):
            new = [S]
            for c in range(p):
                if S.shape[1] == 0:
                    G = np.zeros((n, 0), dtype=np.int64)
                else:
                    Gm = ((self.MJ + self.Mt - c * self.MW) @ S) % p
                    G = (S @ null_p(Gm, p, S.shape[1])) % p
                new.append(self.stage_funcs(c, G))
            S2 = colbasis_p(np.hstack(new), p)
            dims.append(S2.shape[1])
            if S2.shape[1] == S.shape[1]: break
            S = S2
        rkW = rank_p((self.MW @ S) % p, p) if S.shape[1] else 0
        return S.shape[1], rkW, dims

PRIMES = [31, 37, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113]

def good_prime(W, inv, p):
    try:
        ms = ModSpace(W, p)
    except AssertionError:
        return None
    if ms.x != inv['x'] or ms.b != inv['b']: return None
    return ms
