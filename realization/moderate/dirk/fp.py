"""Linear algebra modulo a prime P < 2^31 with numpy int64."""
import numpy as np
class F:
    def __init__(self, p): self.p = p
    def inv(self, a): a = int(a) % self.p; assert a, 'division by zero'; return pow(a, self.p-2, self.p)
    def rref(self, M):
        p = self.p; M = np.array(M, dtype=np.int64) % p; r = 0; piv = []
        for j in range(M.shape[1]):
            if r == M.shape[0]: break
            nz = np.nonzero(M[r:, j])[0]
            if len(nz) == 0: continue
            i = r+nz[0]
            if i != r: M[[r, i]] = M[[i, r]]
            M[r] = M[r]*self.inv(M[r, j]) % p
            o = np.nonzero(M[:, j])[0]; o = o[o != r]
            M[o] = (M[o]-M[o, j][:, None]*M[r][None, :]) % p
            piv.append(j); r += 1
        return M[:r], piv
    def rank(self, M): return len(self.rref(M)[1])
    def null(self, M):
        """basis (rows) of {x: M x = 0}"""
        M = np.array(M, dtype=np.int64); R, piv = self.rref(M); n = M.shape[1]; fr = [j for j in range(n) if j not in set(piv)]
        N = np.zeros((len(fr), n), dtype=np.int64)
        for a, j in enumerate(fr):
            N[a, j] = 1
            for i, q in enumerate(piv): N[a, q] = (-R[i, j]) % self.p
        return N
    def solve(self, M, v):
        """one solution of M x = v, or None"""
        M = np.array(M, dtype=np.int64); n = M.shape[1]; R, piv = self.rref(np.concatenate([M, np.array(v, dtype=np.int64).reshape(-1, 1)], 1))
        if piv and piv[-1] == n: return None
        x = np.zeros(n, dtype=np.int64)
        for i, q in enumerate(piv): x[q] = R[i, n]
        return x
    def mul(self, A, B):
        """matrix product; splits to avoid overflow"""
        p = self.p; A = np.asarray(A, dtype=np.int64) % p; B = np.asarray(B, dtype=np.int64) % p
        if p < 1 << 20: 
            assert A.shape[-1] < 1 << 22; return A@B % p
        Ah, Al = A >> 16, A & 65535
        return (((Ah@B) % p << 16) % p+(Al@B) % p) % p
    def sqrt(self, a):
        a = int(a) % self.p
        if a == 0: return 0
        if pow(a, (self.p-1)//2, self.p) != 1: return None
        assert self.p % 4 == 3; return pow(a, (self.p+1)//4, self.p)
