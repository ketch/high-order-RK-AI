"""The lower bound: sharpness and random tests of the matrix lemmas, and the whole chain (defect spaces, E, X, B, T, ranks (i)-(v), jump
inequalities) on tableaux, once with all trees and once with the caterpillar words only. Modulo PR."""
import random, sys, math
from finite import finite_method
from sharp import *
K = Field(); rnd = random.Random(3)


def rref(M):
    M = M.copy() % PR; piv = []; r = 0
    for j in range(M.shape[1]):
        nz = np.nonzero(M[r:, j])[0] if r < len(M) else []
        if not len(nz): continue
        q = r+int(nz[0]); M[[r, q]] = M[[q, r]]; M[r] = M[r]*pow(int(M[r, j]), -1, PR) % PR
        f = M[:, j].copy(); f[r] = 0; M = (M - K.dot(f[:, None], M[r:r+1])) % PR
        piv.append(j); r += 1
    return M[:r], piv


rank = lambda M: len(rref(M)[1]) if M.size else 0
inverse = lambda M: rref(np.concatenate([M, np.eye(len(M), dtype=np.int64)], 1))[0][:, len(M):]
cut = lambda T: max([rank(T[:k, k:]) for k in range(1, len(T))] or [0])
comm = lambda x, T: (np.eye(len(T), dtype=np.int64) + x[:, None]*T - T*x[None, :]) % PR


def matrix_lemmas():
    for q in range(0, 4):
        for rho in range(1, 5):                # the sharp examples
            n = (2*q+1)*rho; x = np.array(rnd.sample(range(1, PR), n)); T = np.zeros((n, n), dtype=np.int64)
            for i in range(n):
                for j in range(n):
                    if i != j and i//(2*q+1) == j//(2*q+1): T[i, j] = pow(int(x[i]-x[j]), -1, PR)
            assert cut(T) == q and rank(comm(x, T)) == rho
    print("matrix lemma: N = (2q+1) rho attained for q <= 3, rho <= 4")
    worst = 0
    for _ in range(3000):                       # T_ij = K_ij/(x_i-x_j) for a random K of rank rho with K_ij = [i=j] on equal nodes is hard to
        N = rnd.randint(2, 9); rho = rnd.randint(1, 3)  # sample; use distinct nodes and K = a b with a_i b_i = 1, on a random block structure
        x = np.array(rnd.sample(range(1, PR), N)); a = np.array([[rnd.choice([0, 1, 1, rnd.randrange(PR)]) for _ in range(rho)] for _ in range(N)]); b = np.zeros((rho, N), dtype=np.int64)
        for i in range(N):
            if not a[i].any(): a[i, 0] = 1
            c = [rnd.choice([0, rnd.randrange(PR)]) for _ in range(rho)]; l = next(l for l in range(rho) if a[i, l])
            c[l] = 0; c[l] = (1-sum(int(u)*v for u, v in zip(a[i], c)))*pow(int(a[i, l]), -1, PR) % PR; b[:, i] = c
        KK = K.dot(a, b); T = np.zeros((N, N), dtype=np.int64)
        for i in range(N):
            for j in range(N):
                if i != j: T[i, j] = int(KK[i, j])*pow(int(x[i]-x[j]), -1, PR) % PR
        assert (comm(x, T) == KK).all(); q, r = cut(T), rank(KK); assert N <= (2*q+1)*r; worst = max(worst, N/((2*q+1)*r))
    print("matrix lemma: 3000 random matrices with distinct nodes, no violation; largest N/((2q+1) rho) =", round(worst, 3))


def spaces(A, c, z, jmax, cat):
    """bases of Prof_j, rows (stage vector | coefficients of f), j = 0..jmax"""
    s, L = len(c), jmax+2; iv = [0]+[pow(i, -1, PR) for i in range(1, L+1)]

    def up(R, integ):
        f = np.zeros((len(R), L), dtype=np.int64)
        for i in range(L-1): f[:, i+1] = R[:, s+i]*(iv[i+1] if integ else 1) % PR
        return np.concatenate([K.dot(A, R[:, :s].T.copy()).T if integ else R[:, :s]*c % PR, f], 1)
    one = np.zeros((1, s+L), dtype=np.int64); one[0, :s] = z; one[0, s] = 1; out = [rref(one)[0]]
    for j in range(1, jmax+1):
        new = [out[-1], up(out[-1], True), up(out[-1], False)]
        if not cat:                             # products of Prof_i and Prof_{j-i}
            for i in range(1, j//2+1):
                U, V = out[i], out[j-i]
                for u in U:
                    f = np.zeros((len(V), L), dtype=np.int64)
                    for a in range(i+1):
                        if u[s+a]: f[:, a:] = (f[:, a:] + int(u[s+a])*V[:, s:s+L-a]) % PR
                    new.append(np.concatenate([V[:, :s]*u[:s] % PR, f], 1))
                    new = [rref(np.concatenate(new))[0]]
        out.append(rref(np.concatenate(new))[0])
    return out


def defects(R, s):
    M, piv = rref(np.concatenate([R[:, s:], R[:, :s]], 1)); L = R.shape[1]-s
    return rref(M[[i for i, p in enumerate(piv) if p >= L]][:, L:])[0] if any(p >= L for p in piv) else np.zeros((0, s), dtype=np.int64)


def chain(name, A, c, z, b, p, cat):
    """all inequalities of Lemmas 'reflected separation', 'ranks', 'reflected jump' at the levels j = 0..p-1"""
    s = len(c); Pf = spaces(A, c, z, p, cat); hb = np.array([pow(i+1, -1, PR) for i in range(p+2)])
    R = Pf[p-1]; assert not ((K.dot(R[:, :s], b[:, None])-K.dot(R[:, s:], hb[:, None])) % PR).any(), "not of order p"
    De = [defects(R, s) for R in Pf]; dims = [len(d) for d in De]; inf = []
    pw = [z % PR]
    for _ in range(p): pw.append(pw[-1]*c % PR)
    for j in range(p):
        U, piv = (rref(De[j]) if len(De[j]) else (De[j], [])); m = min(j, p-1-j)
        red = lambda V: (V - K.dot(V[:, piv], U)) % PR if piv else V % PR              # this is pr Lambda (zero at the pivots)
        g = dims[j+1]-dims[j]; GC = red(U*c % PR); u = rank(GC); assert u <= g
        Ea = red(np.array(pw[:m+2])); assert rank(Ea[:m+1]) == m+1                     # reflected separation
        kept = rref(Ea[:m+1])[1]; E = Ea[:m+1][:, kept].T.copy(); x = c[kept]          # columns: polynomials 1..t^m
        dd = np.zeros((m+1, m+1), dtype=np.int64)
        for i in range(m): dd[i, i+1] = i+1
        Ei = inverse(E); T = K.dot(K.dot(E, dd), Ei); q, rho = cut(T), rank(comm(x, T))
        assert q <= g+1 and rho <= 2*u+3 and m+1 <= (2*q+1)*rho and m+1 <= (2*g+3)*(2*u+3)
        if len(set(map(int, c))) == s: assert m+1 <= (g+1)*(2*g+4)
        inf.append((g, u, q, rho))
    print(f"{name}, order {p}, {s} stages, {'caterpillar words only' if cat else 'all trees'}: dim D_j = {dims}; (g,u,q,rho) = {inf}", flush=True)


def ones(A): return np.array([int(sum(map(int, r)) % PR) for r in A])


matrix_lemmas()
for p in (4, 6, 8):
    _, A, B, _ = finite_method(p); b = B.sum(0) % PR; s = len(A)
    for cat in (False, True): chain("finite construction", A, ones(A), np.ones(s, dtype=np.int64), b, p, cat)
for p in (6, 8, 10):
    A, b, _ = endpoint_method(K, p, 800)
    for cat in (False, True): chain("endpoint construction", A, ones(A), np.ones(len(A), dtype=np.int64), b, p, cat)
# methods for the caterpillar conditions only: one joined circuit, input 1, output integral over [0,1]
for p, ws in ((6, (3, 3)), (9, (3, 3, 3)), (12, (4, 4, 4))):   # words through length p-1
    src = site_source(K); C = None
    for w in ws: Cn = block(K, p, w, 2, src(w+6)); C = Cn if C is None else join(K, C, Cn, p)
    X, B, E, P = C; b = K.dot(np.array([[pow(i+1, -1, PR) for i in range(p)]]), P)[0]; z = E[:, 0].copy()
    chain("circuit", B, np.array(X), z, b, p, True)
    if p > 6: continue                         # the closure under products is slow for the larger circuits
    try: chain("circuit", B, np.array(X), z, b, p, False)
    except AssertionError as e: print("   the same method with all trees:", e)
