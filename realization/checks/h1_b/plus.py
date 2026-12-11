"""Model+ (checker B of growth14): stage functional f at node c with history g iff
   g(u) + c f(v) = f(Ju + tv)  for all u, v in W1 with Ju + tv in W1.
Levels in model+ (W1 = Q_1(W)): L+_c (g = 0), N+_c (g in span of all L+), closure+; and "Lemma I+":
R injective on the external direct sum of the N+_c.
usage: python3 plus.py P BASISFILE ...      or imported (lemI_plus(W, p))
"""
import sys, ast
import numpy as np
from lemi import *

class PlusSpace:
    def __init__(self, W, p):
        self.p = p
        ms = ModSpace(W, p); self.ms = ms
        W = np.array([[int(a) % p for a in row] for row in W], dtype=np.int64)
        D = W.shape[1]                     # coords t^1..t^D, W1 inside; Ju, tv need one more coordinate
        Wp = np.hstack([W, np.zeros((W.shape[0], 1), dtype=np.int64)])
        Dp = D + 1
        Jm = np.zeros((Dp, Dp), dtype=np.int64); Tm = np.zeros((Dp, Dp), dtype=np.int64)
        for m in range(Dp - 1):
            Jm[m, m + 1] = pow(m + 2, p - 2, p); Tm[m, m + 1] = 1
        B, pv = rref_p(np.vstack([Wp, (Wp @ Jm) % p, (Wp @ Tm) % p]), p)   # W1 basis rows (n x Dp)
        n = B.shape[0]; self.n = n; self.x = ms.x
        assert n == ms.n
        JB = (B @ Jm) % p; TB = (B @ Tm) % p
        ann = null_p(B, p, Dp)              # Dp x (Dp - n): columns a with B a = 0
        # (a, a') in F^n x F^n with (a JB + a' TB) in W1  <=>  (a JB + a' TB) ann = 0
        M = np.hstack([(JB @ ann) % p, (TB @ ann) % p]) if False else None
        Cm = np.vstack([(JB @ ann) % p, (TB @ ann) % p])                # (2n) x (Dp-n)
        Qp = null_p(Cm.T % p, p, 2 * n)     # columns (a; a')
        self.A1 = Qp[:n, :]; self.A2 = Qp[n:, :]
        Z = (self.A1.T @ JB + self.A2.T @ TB) % p                       # rows: z vectors in W1 (Dp coords)
        # coordinates of z in B: since B is RREF, coords = z[pivots]
        self.Zc = Z[:, pv] % p                                           # (#rel) x n
        assert np.array_equal((self.Zc @ B) % p, Z)
        # restriction to W: coordinates of W in B
        self.MW = Wp[:, pv] % p
        self.MWB = (self.MW @ B) % p
        assert np.array_equal(self.MWB, Wp)

    def stage(self, c, G):
        """f with g(u) + c f(v) = f(z) for all relations, g in span(G columns)"""
        p, n = self.p, self.n
        m = G.shape[1]
        # rows: f . (c a' - z) + (G y) . a = 0   -> unknowns (f, y)
        F = (c * self.A2.T - self.Zc) % p                                 # (#rel) x n
        Gy = (self.A1.T @ G) % p                                          # (#rel) x m
        Nn = null_p(np.hstack([F, Gy]) % p, p, n + m)
        return colbasis_p(Nn[:n, :], p)

    def levels(self):
        p, n = self.p, self.n
        Z0 = np.zeros((n, 0), dtype=np.int64)
        L = {c: self.stage(c, Z0) for c in range(p)}
        L = {c: v for c, v in L.items() if v.shape[1]}
        S1 = colbasis_p(np.hstack(list(L.values())), p) if L else Z0
        N = {c: self.stage(c, S1) for c in range(p)}
        N = {c: v for c, v in N.items() if v.shape[1]}
        return L, S1, N

    def lemmaI(self):
        L, S1, N = self.levels()
        if not N: return True, 0, 0, L, N
        Ns = np.hstack(list(N.values()))
        tot = Ns.shape[1]; rk = rank_p((self.MW @ Ns) % self.p, self.p)
        return rk == tot, tot, rk, L, N

    def closure(self, maxit=50):
        p, n = self.p, self.n
        S = np.zeros((n, 0), dtype=np.int64); dims = []
        for it in range(maxit):
            new = [S] + [self.stage(c, S) for c in range(p)]
            S2 = colbasis_p(np.hstack(new), p); dims.append(S2.shape[1])
            if S2.shape[1] == S.shape[1]: break
            S = S2
        return S.shape[1], dims

if __name__ == '__main__':
    p = int(sys.argv[1])
    for fn in sys.argv[2:]:
        W = ast.literal_eval(open(fn).read())
        ps = PlusSpace(W, p)
        ok, tot, rk, L, N = ps.lemmaI()
        cl, dims = ps.closure()
        print(fn, 'x', ps.x, 'b', ps.n - ps.x, 'model+: Lemma I+', ok, 'sum dim N+', tot, 'rank on W', rk,
              'nodes L+', {c: v.shape[1] for c, v in L.items()}, 'N+', {c: v.shape[1] for c, v in N.items()}, 'closure+', cl, dims)
