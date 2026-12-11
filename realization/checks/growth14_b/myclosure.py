"""myclosure.py (checker B of growth14): own implementation of the closure of growth14/NOTES.md 3.1, derived from
[G10] (growth10/NOTES.md) Lemma 5, (3.1) there, modulo a prime P.

Model.  W in V_k (polynomials of degree <= k vanishing at 0), x = dim W; W1 = Q_1(W) = W + JW + tW (a larger W1 only adds
functionals that are free, so it changes nothing); b = dim W1 - x.  Functionals f on W1 (row vectors in coordinates of a
basis of W1).  S_0 = 0; S_(r+1) = S_r + sum over c in F_P of
    F_c(S_r) = { f : exists g in S_r with  f((t-c)w) = 0,  f(Jw) = g(w),  g(Jw) + g(tw) - c g(w) = 0  for all w in W }.
W is "killed" iff S_infinity = W1*.

W is given as the common kernel in V_k of a list R of functionals on V_k (each a vector of its values at t^1..t^k).
E(n, xi): n >= 0: f -> (J^n f)(xi);  n = -m < 0: f -> f^(m)(xi).   coef(i): coefficient of t^i."""
import numpy as np, random, sys, itertools, time

class Field:
    def __init__(self, P): self.P = P
    def inv(self, a): return pow(int(a) % self.P, self.P - 2, self.P)
    def rref(self, M):
        P = self.P; M = np.array(M, dtype=np.int64) % P
        if M.size == 0: return M.reshape(M.shape[0] if M.ndim == 2 else 0, M.shape[1] if M.ndim == 2 else 0), []
        r = 0; piv = []
        rows, cols = M.shape
        for c in range(cols):
            if r == rows: break
            nz = np.nonzero(M[r:, c])[0]
            if len(nz) == 0: continue
            i = r + nz[0]
            if i != r: M[[r, i]] = M[[i, r]]
            M[r] = (M[r]*self.inv(M[r, c])) % P
            col = M[:, c].copy(); col[r] = 0
            nzr = np.nonzero(col)[0]
            if len(nzr): M[nzr] = (M[nzr] - np.outer(col[nzr], M[r])) % P
            piv.append(c); r += 1
        return M[:r], piv
    def rank(self, M): return len(self.rref(M)[1]) if len(M) else 0
    def null(self, M, n):
        """basis (rows) of {v in F^n : M v = 0}"""
        if len(M) == 0: return np.eye(n, dtype=np.int64)
        R, piv = self.rref(M); free = [j for j in range(n) if j not in piv]
        B = []
        for fj in free:
            v = np.zeros(n, dtype=np.int64); v[fj] = 1
            for i, pj in enumerate(piv): v[pj] = (-R[i, fj]) % self.P
            B.append(v)
        return np.array(B, dtype=np.int64).reshape(len(B), n)
    def span(self, rows, n):
        if len(rows) == 0: return np.zeros((0, n), dtype=np.int64)
        return self.rref(np.array(rows, dtype=np.int64).reshape(-1, n))[0]

def fact(n, P):
    r = 1
    for i in range(2, n + 1): r = r*i % P
    return r

def E(n, xi, D, P):
    """functional on V_D as values at t^1..t^D"""
    v = []
    for i in range(1, D + 1):
        if n >= 0:
            v.append(pow(xi, i + n, P)*fact(i, P)*pow(fact(i + n, P), P - 2, P) % P)
        else:
            m = -n
            v.append(0 if i < m else fact(i, P)*pow(fact(i - m, P), P - 2, P)*pow(xi, i - m, P) % P)
    return np.array(v, dtype=np.int64)

def coef(i, D):
    v = np.zeros(D, dtype=np.int64); v[i - 1] = 1; return v

class Model:
    def __init__(self, P, k, R):
        self.P = P; self.k = k; F = self.F = Field(P); D = k + 1
        R = np.array(R, dtype=np.int64).reshape(-1, k) % P
        Wk = F.null(R, k)                                   # basis of W in V_k
        self.x = len(Wk)
        W = np.zeros((self.x, D), dtype=np.int64); W[:, :k] = Wk          # in V_(k+1) coordinates
        Jm = np.zeros((D, D), dtype=np.int64); Tm = np.zeros((D, D), dtype=np.int64)
        for i in range(1, D):                               # t^i -> J: t^(i+1)/(i+1), t: t^(i+1)
            Jm[i - 1, i] = F.inv(i + 1); Tm[i - 1, i] = 1
        JW = W @ Jm % P; TW = W @ Tm % P
        B1 = F.span(np.vstack([W, JW, TW]), D) if self.x else np.zeros((0, D), dtype=np.int64)
        self.m = len(B1); self.b = self.m - self.x
        # coordinates in the basis B1: solve c B1 = v
        def coords(V):
            if len(V) == 0: return np.zeros((0, self.m), dtype=np.int64)
            out = []
            Aug = np.hstack([B1.T, np.zeros((D, 1), dtype=np.int64)])
            for v in V:
                Aug[:, -1] = v
                Rr, piv = F.rref(Aug)
                assert self.m not in piv, 'not in span'
                sol = np.zeros(self.m, dtype=np.int64)
                for i, pj in enumerate(piv): sol[pj] = Rr[i, -1]
                out.append(sol)
            return np.array(out, dtype=np.int64)
        self.Wc, self.JWc, self.TWc = coords(W), coords(JW), coords(TW)
        self.Wk = Wk
        # model+ (checker B): all triples (u, v, z) in W1^3 with Ju + tv = z (in V_(k+2)); coordinates in the basis B1
        D2 = k + 2
        Jb = np.zeros((self.m, D2), dtype=np.int64); Tb = np.zeros((self.m, D2), dtype=np.int64); Ib = np.zeros((self.m, D2), dtype=np.int64)
        for r in range(self.m):
            for i in range(1, D + 1):
                a = B1[r, i - 1]
                if a: Jb[r, i] = a*F.inv(i + 1) % P; Tb[r, i] = a; Ib[r, i - 1] = a
        Mmap = np.vstack([Jb, Tb, (-Ib) % P])                 # (u, v, z) coordinates -> Ju + tv - z
        self.K = F.null(Mmap.T % P, 3*self.m) if self.m else np.zeros((0, 0), dtype=np.int64)
    def has_monomial(self):
        k = self.k
        for a in range(1, k + 1):
            if self.F.rank(np.vstack([self.Wk, coef(a, k)])) == self.x: return True
        return False
    def step(self, S, c):
        """F_c(S): basis of the f-parts (rows of length m)"""
        P = self.P; m = self.m; s = len(S)
        Wc, JWc, TWc = self.Wc, self.JWc, self.TWc
        eqs = []
        for j in range(self.x):
            a = (TWc[j] - c*Wc[j]) % P
            eqs.append(np.concatenate([a, np.zeros(s, dtype=np.int64)]))
            bw = (S @ Wc[j]) % P if s else np.zeros(0, dtype=np.int64)
            eqs.append(np.concatenate([JWc[j], (-bw) % P]))
            if s:
                cw = (S @ ((JWc[j] + TWc[j] - c*Wc[j]) % P)) % P
                eqs.append(np.concatenate([np.zeros(m, dtype=np.int64), cw]))
        Nn = self.F.null(np.array(eqs, dtype=np.int64), m + s)
        return Nn[:, :m] % P
    def step_plus(self, S, c):
        """model+: f, g = lam S with g(u) + c f(v) - f(z) = 0 for every (u, v, z) in K"""
        P = self.P; m = self.m; s = len(S)
        eqs = []
        for row in self.K:
            u, v, z = row[:m], row[m:2*m], row[2*m:]
            fpart = (c*v - z) % P
            lpart = (S @ u) % P if s else np.zeros(0, dtype=np.int64)
            eqs.append(np.concatenate([fpart, lpart]))
        Nn = self.F.null(np.array(eqs, dtype=np.int64).reshape(len(eqs), m + s), m + s)
        return Nn[:, :m] % P
    def closure(self, nodes=None, rounds=None, trace=False, plus=False):
        P = self.P; m = self.m
        nodes = range(P) if nodes is None else nodes
        S = np.zeros((0, m), dtype=np.int64); hist = []
        r = 0
        while True:
            new = [S]; used = []
            for c in nodes:
                Fc = self.step_plus(S, c) if plus else self.step(S, c)
                if len(Fc) and self.F.rank(np.vstack([S, Fc])) > len(S): used.append(c)
                new.append(Fc)
            S2 = self.F.span(np.vstack(new), m)
            hist.append((len(S2), used if trace else len(used)))
            r += 1
            if len(S2) == len(S) or (rounds and r >= rounds): S = S2; break
            S = S2
        return len(S), hist
    def killed(self, **kw):
        if self.x == 0: return True, []
        d, h = self.closure(**kw); return d == self.m, h

if __name__ == '__main__':
    # controls and the examples of growth14/logs/sharp_examples.log
    for P in (43, 59, 101):
        print('P =', P)
        for k, R in [(3, [E(2, 3, 3, P)]), (4, [E(2, 3, 4, P)]), (3, [E(1, 5, 3, P)]), (4, [E(1, 5, 4, P)]),
                     (6, [E(2, 3, 6, P), E(2, 7, 6, P)]), (7, [E(2, 3, 7, P), E(2, 7, 7, P)]),
                     (8, [E(n, 3, 8, P) for n in (2, 3)] + [E(n, 7, 8, P) for n in (2, 3)]),
                     (9, [E(2, xi, 9, P) for xi in (3, 7, 11)]), (10, [E(2, xi, 10, P) for xi in (3, 7, 11)])]:
            t0 = time.time(); M = Model(P, k, R); K, h = M.killed()
            print('  k=%d  x=%d b=%d  monomial=%s  killed=%s  rounds=%s  (%.1fs)' % (k, M.x, M.b, M.has_monomial(), K, h, time.time() - t0), flush=True)
