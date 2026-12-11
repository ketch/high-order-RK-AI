"""modtools.py: exact linear algebra modulo a prime P for DIRK tableaux (type O, stage 1 = origin, eta = 1, c = A1).
F_k (columns with polynomial 0, words of length <= k), pivots, rows R_k(m) (rows on stages 2..m orthogonal to F_k), their
functionals on T_k (moments nu_j(r) = r(t^j)/j!, j = 1..k), U_k(m), dimensions of columns L_k(s).
Used by the other scripts of this folder; reads the DUMP files of open_k (first line 'P n', then the rows of A, then c)."""
import itertools
def inv(a, P): return pow(a % P, P-2, P)
def rref(M, P, ncols=None):
    M = [list(r) for r in M]; m = len(M); n = ncols if ncols is not None else (len(M[0]) if M else 0); piv = []; r = 0
    for c in range(n):
        i = next((i for i in range(r, m) if M[i][c] % P), None)
        if i is None: continue
        M[r], M[i] = M[i], M[r]; iv = inv(M[r][c], P); M[r] = [x*iv % P for x in M[r]]
        for t in range(m):
            if t != r and M[t][c] % P:
                f = M[t][c]; M[t] = [(x - f*y) % P for x, y in zip(M[t], M[r])]
        piv.append(c); r += 1
        if r == m: break
    return M[:r], piv
def nullspace(M, n, P):
    R, piv = rref(M, P, n) if M else ([], [])
    free = [j for j in range(n) if j not in piv]; out = []
    for f in free:
        v = [0]*n; v[f] = 1
        for i, pc in enumerate(piv): v[pc] = (-R[i][f]) % P
        out.append(v)
    return out
def read_dumps(fn):
    out = []; L = [l.split() for l in open(fn) if l.strip()]; i = 0
    while i < len(L):
        P, n = int(L[i][0]), int(L[i][1]); A = [[int(x) for x in L[i+1+r]] + [0]*(n-1-r) for r in range(n)]; c = [int(x) for x in L[i+1+n]]
        out.append((P, A, c)); i += n+2
    return out
class Tab:
    def __init__(s, P, A, c):
        s.P, s.A, s.c, s.n = P, A, c, len(c)
    def mA(s, x): return [sum(s.A[i][j]*x[j] for j in range(i+1)) % s.P for i in range(s.n)]
    def mC(s, x): return [s.c[i]*x[i] % s.P for i in range(s.n)]
    def F(s, kmax):
        """bases (row-reduced, by pivot) of F_1..F_kmax; F[k] list of columns"""
        P = s.P; n = s.n; Fs = {0: []}; cur = []
        for k in range(1, kmax+1):
            ck1 = [pow(s.c[i], k-1, P) for i in range(n)]; ck = [pow(s.c[i], k, P) for i in range(n)]
            mu = [(a - b*inv(k, P)) % P for a, b in zip(s.mA(ck1), ck)]
            gen = [mu] + [s.mA(x) for x in cur] + [s.mC(x) for x in cur] + cur
            R, piv = rref(gen, P, n) if any(any(v) for v in gen) else ([], [])
            cur = R; Fs[k] = R
        return Fs
    @staticmethod
    def pivots(B, P):
        return sorted(next(i for i, x in enumerate(v) if x % P) for v in B)
    def rows(s, Fk, m):
        """basis of rows on stages 2..m (0-based 1..m-1) orthogonal to the columns Fk"""
        idx = list(range(1, m)); M = [[v[i] for i in idx] for v in Fk]
        ns = nullspace(M, len(idx), s.P) if Fk else [[1 if j == t else 0 for j in range(len(idx))] for t in range(len(idx))]
        return [[0] + r + [0]*(s.n-m) for r in ns]
    def moments(s, r, k):
        """nu_j(r) = r(t^j)/j!, j = 1..k (eta = 1)"""
        P = s.P; out = []; fact = 1
        for j in range(1, k+1):
            fact = fact*j % P; out.append(sum(r[i]*pow(s.c[i], j, P) for i in range(s.n)) % P * inv(fact, P) % P)
        return out
    def U(s, k, m, Fs=None):
        """U_k(m) as coefficient vectors (t^1..t^k) of polynomials killed by R_k(m); also rank of the action"""
        Fs = Fs or s.F(k); R = s.rows(Fs[k], m); P = s.P
        act = [[sum(r[i]*pow(s.c[i], j, P) for i in range(s.n)) % P for j in range(1, k+1)] for r in R]
        rk = len(rref(act, P, k)[0]) if act else 0
        return nullspace(act, k, P) if act else [[1 if j == t else 0 for j in range(k)] for t in range(k)], len(R), rk
