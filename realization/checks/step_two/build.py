"""Build systems (A, D, z) stage by stage with prescribed rows orthogonal to F_k, F_{k+1}, F_{k+2}, exactly modulo a prime, and analyze any system from the definitions.
o = 1: type I (A z = D z, d_1 = 0, stage 1 is dropped for rows); o = 1 with base(rowsum=False): type II (A z != D z, d_1 = 0, z_1 != 0); o = 0: type III (A z != D z).  Own code; used by test_blocks.py and test_random.py."""
import numpy as np, random
from math import factorial
I64 = np.int64
def rref(M, P):
    M = np.array(M, dtype=I64) % P; piv = []; r = 0
    for c in range(M.shape[1]):
        if r == len(M): break
        nz = np.flatnonzero(M[r:, c])
        if not nz.size: continue
        i = r + nz[0]; M[[r, i]] = M[[i, r]]; M[r] = M[r]*pow(int(M[r, c]), -1, P) % P
        f = M[:, c].copy(); f[r] = 0; idx = np.flatnonzero(f)
        if idx.size: M[idx] = (M[idx] - f[idx, None]*M[r][None]) % P
        piv.append(c); r += 1
    return M[:r], piv
def rank(M, P): return len(rref(M, P)[1]) if len(M) else 0
def left_free(R, piv, n, P):
    """rows orthogonal to the row space of R (rref): {last stage s: row}"""
    out = {}
    for s in range(n):
        if s in piv: continue
        v = np.zeros(n, dtype=I64); v[s] = 1
        for i, c in enumerate(piv): v[c] = -R[i, s] % P
        out[s] = v
    for s, v in out.items(): assert not v[s+1:].any()
    return out
class Sys:
    def __init__(S, P, k, o, seed):
        S.P, S.k, S.o, S.rng = P, k, o, random.Random(seed); assert P > k + 4
        S.A = np.zeros((0, 0), dtype=I64); S.d = np.zeros(0, dtype=I64); S.z = np.zeros(0, dtype=I64); S.log = []
    def r(S): return S.rng.randrange(1, S.P)
    def append(S, a, c, z, tag=''):
        n = len(S.d); B = np.zeros((n + 1, n + 1), dtype=I64); B[:n, :n] = S.A; B[n, :n] = np.array(a) % S.P
        S.A, S.d, S.z = B, np.append(S.d, c % S.P), np.append(S.z, z % S.P); S.log.append(tag)
    def base(S, n0, rowsum=True):
        for s in range(n0):
            a = [S.r() for _ in range(s)]; c = 0 if S.o and s == 0 else S.rng.randrange(40, S.P); z = S.r()      # nodes < 40 are kept for the prepared stages
            if S.o and s and rowsum: a[0] = (c*z - sum(int(x)*int(y) for x, y in zip(a[1:], S.z[1:])))*pow(int(S.z[0]), -1, S.P) % S.P
            S.append(a, c, z, 'base')
    def F(S, K):
        """F_0..F_K from the definition: spanned by w(A,D)(A D^(j-1) z - D^j z/j), |w|+j <= K.  Each as rref rows."""
        P = S.P; n = len(S.d); out = [(np.zeros((0, n), dtype=I64), [])]; pw = S.z.copy()
        for j in range(1, K + 1):
            B = out[-1][0]; nx = pw*S.d % P
            g = (S.A @ pw % P - nx*pow(j, -1, P)) % P; pw = nx
            out.append(rref(np.vstack([B, B @ S.A.T % P, B*S.d % P, g[None]]), P))
            if S.o: assert not out[-1][0][:, 0].any()
        return out
    def nu(S, rows, K):
        P = S.P; T = []; pw = S.z.copy()
        for j in range(1, K + 1): pw = pw*S.d % P; T.append(pw*pow(factorial(j), -1, P) % P)
        return np.array(rows, dtype=I64).reshape(-1, len(S.d)) @ np.array(T).T % P
    def solve(S, c, j, targets, Fs, main=None):
        """rows u = e_s - la at a new stage s with node c, orthogonal to F_j, with (nu_0,nu_1..nu_k)(u) in span(targets), nu_0 only in type III (None: no condition).
        Unknowns la (stages >= o), a (the new row of A), z_s, coefficients of the targets.  The equations are homogeneous in these unknowns
        (u_s = 1 enters only through c^i z_s), so every solution is admissible."""
        P, k, o = S.P, S.k, S.o; n = len(S.d); m = n - o; nt = 0 if targets is None else len(targets); w = m + n + 1 + nt; E = []
        B = Fs[j-1][0]; AB = B @ S.A.T % P; DB = B*((S.d - c) % P) % P; q = len(B)
        X = np.zeros((2*q, w), dtype=I64)
        X[:q, :m] = -AB[:, o:]; X[:q, m:m+n] = B; X[q:, :m] = DB[:, o:]; E.append(X % P)
        pw = [S.z]
        for i in range(k + 3): pw.append(pw[-1]*S.d % P)
        X = np.zeros((j + (k + 1 if targets is not None else 0), w), dtype=I64)
        for i in range(1, j + 1):
            iv = pow(i, -1, P); X[i-1, :m] = (-(S.A @ pw[i-1]) + pw[i]*iv)[o:] % P; X[i-1, m:m+n] = pw[i-1]; X[i-1, m+n] = -pow(c, i, P)*iv % P
        if targets is not None:
            for i in range(o, k + 1):                                                  # nu_0 is imposed in type III only (rows act on constants there)
                iv = pow(factorial(i), -1, P); X[j+i, :m] = -pw[i][o:]*iv % P; X[j+i, m+n] = pow(c, i, P)*iv % P
                for t in range(nt): X[j+i, m+n+1+t] = -int(targets[t][i]) % P
        E.append(X); R, piv = rref(np.vstack(E), P); fr = [x for x in range(w) if x not in piv]
        return R, piv, fr, w, m, n
    def sample(S, c, j, targets, Fs):
        R, piv, fr, w, m, n = S.solve(c, j, targets, Fs); x = np.zeros(w, dtype=I64)
        for f in fr: x[f] = S.rng.randrange(S.P)
        for i, p in enumerate(piv): x[p] = -int(R[i, fr] @ x[fr] % S.P) % S.P
        return x[m:m+n], int(x[m+n]), x[m+n+1:w]
    def add(S, c, level, targets, tag, need=0):
        """append a random admissible stage; the coefficient of targets[need] must not be 0"""
        a, z, t = S.sample(c, level, targets, S.F(level - 1))
        if targets and len(targets) and need is not None: assert t[need], ('target impossible', tag)
        S.append(a, c, z, tag)
    def new_possible(S, c, level, Zbasis, Fs):
        """is there an admissible row at node c, orthogonal to F_level, with moments outside span Zbasis?"""
        R, piv, fr, w, m, n = S.solve(c, level, None, Fs); P, k, o = S.P, S.k, S.o
        N = np.zeros((len(fr), w), dtype=I64)
        for a, f in enumerate(fr): N[a, f] = 1; N[a, piv] = -R[:, f] % P
        pw = S.z.copy(); M = []
        for i in range(1, k + 1):
            pw = pw*S.d % P; iv = pow(factorial(i), -1, P); M.append((-(N[:, :m] @ pw[o:] % P) + N[:, m+n]*pow(c, i, P)) % P*iv % P)
        M = np.array(M).T; r0 = rank(Zbasis, P) if len(Zbasis) else 0
        return rank(np.vstack([Zbasis, M]) if len(Zbasis) else M, P) - r0
    def f2(S):
        """(F2): no row u != 0 on the stages > o, orthogonal to F_2, with uA = 0 (on stages > o) and uD = la u"""
        P, o = S.P, S.o; n = len(S.d); F2 = S.F(2)[2][0][:, o:]
        for la in set(S.d.tolist()):
            idx = [i for i in range(o, n) if S.d[i] == la]
            M = np.vstack([S.A[idx][:, o:].T, F2[:, [i - o for i in idx]]])
            if rank(M, P) < len(idx): return False
        return True
def analyze(S, minimal, kk=None, strict=True):
    """all statements of NOTES.md, Sections 1 to 3, for degree k, from the definitions.  Returns the events and statistics."""
    P, o = S.P, S.o; k = kk or S.k; n = len(S.d); Fs = S.F(k + 2); V = {}
    for j in (k, k + 1, k + 2):
        R, piv = rref(Fs[j][0][:, o:], P) if len(Fs[j][0]) else (np.zeros((0, n - o), dtype=I64), [])
        V[j] = {s: np.concatenate([np.zeros(o, dtype=I64), v]) for s, v in left_free(R, piv, n - o, P).items()}
        V[j] = {s + o: v for s, v in V[j].items()}
    assert set(V[k+2]) <= set(V[k+1]) <= set(V[k])
    Z = np.zeros((0, k), dtype=I64); W = np.zeros((0, k + 1), dtype=I64); ev = []; kap = 0; X = False; bused = frees = dimV1 = run = run0 = dimV = 0; runs = []; startZ = startW = 0
    Za = Z; Wa = W
    def grow(M, v): Q = rref(np.vstack([M, v]), P)[0]; return Q, len(Q) > len(M)
    for s in sorted(V[k]):
        free = s not in V[k+1]; b = not free and s not in V[k+2]; Z0, W0 = Z, W
        Z, dz = grow(Z, S.nu(V[k][s], k)); dw = False
        if not free: W, dw = grow(W, S.nu(V[k+1][s], k + 1))
        kind = ('free ' + ('new' if dz else 'old')) if free else {(1, 1): 'regular', (0, 1): 'down', (0, 0): 'nothing'}[(int(dz), int(dw))]
        kap = len(Z) - len(W); assert kap >= 0 or len(Z) == k
        if minimal:
            if not dimV: assert free                                                   # (a)
            if not free and not bused: assert b                                        # (b)
            if not X and not dz: assert kind in ('free old', 'down')                   # (c)
        X = X or not dz; bused += b; frees += free; dimV += 1; dimV1 += not free
        if kind in ('free new', 'free old', 'down'): run = run0 = 0; Za, Wa = Z, W
        elif b: run = 0; run0 += dz; Za, Wa = Z, W
        else: run += dz; run0 += dz
        if dz and not free and not b and minimal:                                      # S^2 = 0 and T diagonalizable on Q, exact block
            q = len(Z) - len(Za); assert q == run == len(W) - len(Wa)
            if q > 1: assert check_Q(Z, W, Za, Wa, k, P, set(S.d.tolist()))
        if len(Z0) < k:
            assert run <= 2*kap + 1, ('Lemma 1', s, run, kap)
            if kap == 0: assert run0 <= 1, ('Lemma 2', s)
            if minimal and not X:
                assert run <= 2*kap
                if bused == 1: assert dimV1 <= 2, ('Lemma 3, sharper form', s)
                if frees == 1 and k >= 5: assert dimV <= 3, ('Lemma 4', s)
            runs.append((kap, int(X), run))
        ev.append((s, kind + (' b' if b else ''), int(S.d[s]), kap))
    return dict(events=ev, N=len(Z), g=len(V[k]) - len(V[k+1]), h=len(V[k+1]) - len(V[k+2]), runs=runs, Z=Z, W=W, dims=[len(f[0]) for f in Fs])
def check_Q(Z, W, Za, Wa, k, P, nodes):
    """On Q = W_b/W_a = Z_b/Z_a: S^2 = 0 and prod (T - node) = 0."""
    C = []                                                                             # representatives in W_b of a basis of Q
    cur = Wa
    for v in W:
        t = rref(np.vstack([cur, v]), P)[0]
        if len(t) > len(cur): C.append(v); cur = t
    q = len(C); C = np.array(C); G = np.vstack([Za, C[:, :k]]); assert rank(G, P) == len(Za) + q == len(Z)
    def coord(v):
        M = np.hstack([G.T, (v % P)[:, None]]); R, piv = rref(M, P); assert piv == list(range(len(G))); return R[len(Za):, -1]
    s = np.array([coord(v[1:]) for v in C]); t = np.array([coord(v[1:]*np.arange(2, k + 2)) for v in C])
    assert not (s @ s % P).any(); assert not ((t @ s - s @ t - s @ s) % P).any()       # row action: DA - AD = A^2
    M = np.eye(q, dtype=I64)
    for c in nodes: M = M @ ((t - c*np.eye(q, dtype=I64)) % P) % P
    assert not M.any(); return True
