"""closure.py: test of the (3.1) model of [G10] Lemma 5 for b = dim W1 - dim W = 2, 3, modulo a prime P.
Model (valid when F_(k+2) is exhausted at s and no alpha comes later; derived in [G10], proof of Lemma 5, for any b):
  W = U_k(s) (dim x), W1 = U_(k+1)(s) (dim x+b). Each later stage i gives f_i in W1*, node c_i, g_i = sum_{j<i} a_ij f_j with
  (a) f_i((t-c_i)w) = 0,  (b) f_i(Jw) = g_i(w),  (c) g_i(Jw) + g_i(tw) = c_i g_i(w)   for all w in W,
  and the f_i must span W1* (U_(k+1)(n) = 0).
Closure: S_0 = 0, S_(r+1) = S_r + {f : (a),(b),(c) for some node c and some g in S_r}. W can be killed iff the final S is W1*.
Spaces (W, W1) are generated from chains of rows acting as iterated integrals I_j(xi) (j = j0..j0+L) and coefficient functionals
s^l (l <= r), which give dim W1 - dim W = 1 + (number of xi-chains) [P: I_j(xi) A = I_(j+1)(xi), I_j(xi) C = xi I_j(xi) - j I_(j+1)(xi)].
python3 -B closure.py P k  (prints, per configuration, x, b, dim of the closure, killable or not)"""
import sys, itertools, random
P = int(sys.argv[1]) if len(sys.argv) > 1 else 31
def inv(a): return pow(a % P, P - 2, P)
def rref(M):
    M = [[v % P for v in r] for r in M]; piv = []; r = 0
    ncol = len(M[0]) if M else 0
    for c in range(ncol):
        p = next((i for i in range(r, len(M)) if M[i][c]), None)
        if p is None: continue
        M[r], M[p] = M[p], M[r]; iv = inv(M[r][c]); M[r] = [v * iv % P for v in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c]:
                f = M[i][c]; M[i] = [(a - f * b) % P for a, b in zip(M[i], M[r])]
        piv.append(c); r += 1
    return M[:r], piv
def rank(M): return len(rref(M)[0]) if M else 0
def nullspace(M, n):
    if not M: return [[int(i == j) for j in range(n)] for i in range(n)]
    R, piv = rref(M); free = [c for c in range(n) if c not in piv]; out = []
    for fc in free:
        v = [0] * n; v[fc] = 1
        for row, pc in zip(R, piv): v[pc] = (-row[fc]) % P
        out.append(v)
    return out
def solve_coords(B, v):
    """coordinates of v in the basis B (rows), or None"""
    n = len(B); M = [[B[i][j] for i in range(n)] + [v[j]] for j in range(len(v))]
    R, piv = rref(M)
    if n in piv: return None
    x = [0] * n
    for row, pc in zip(R, piv): x[pc] = row[n]
    return x
# polynomials: coefficient lists of t^1..t^D (index 0 <-> t^1)
def Jop(p, D):   # integral from 0
    q = [0] * D
    for i, a in enumerate(p):
        if a and i + 1 < D: q[i + 1] = a * inv(i + 2) % P
        elif a: raise ValueError('degree')
    return q
def Top(p, D):
    q = [0] * D
    for i, a in enumerate(p):
        if a and i + 1 < D: q[i + 1] = a
        elif a: raise ValueError('degree')
    return q
def I(j, xi, D):   # functional f -> (J^j f)(xi) on t^1..t^D:  J^j t^n = n!/(n+j)! t^(n+j)
    out = []
    for n in range(1, D + 1):
        c = 1
        for m in range(n + 1, n + j + 1): c = c * inv(m) % P
        out.append(c * pow(xi, n + j, P) % P)
    return out
def coef(l, D): return [int(n == l) for n in range(1, D + 1)]
def kernel_space(funcs, d, D):
    """polys of degree <= d (in coefficient space of length D) killed by funcs (lists of length D)"""
    rows = [f[:d] for f in funcs]
    ns = nullspace(rows, d) if rows else [[int(i == j) for j in range(d)] for i in range(d)]
    return [v + [0] * (D - d) for v in ns]
def closure_dim(W, W1, D, nodes):
    x, n1 = len(W), len(W1)
    Jm = [solve_coords(W1, Jop(w, D)) for w in W]; Tm = [solve_coords(W1, Top(w, D)) for w in W]; Im = [solve_coords(W1, w) for w in W]
    if any(v is None for v in Jm + Tm + Im): return None
    S = []   # basis of the closure (functionals on W1, coordinates w.r.t. W1 basis)
    while True:
        new = list(S)
        for c in nodes:
            # unknowns: f (n1) and coefficients a of g = sum a_l S_l (len S)
            m = len(S); n = n1 + m; rows = []
            for wi in range(x):
                # (a) f(T w) - c f(w) = 0
                rows.append([(Tm[wi][q] - c * Im[wi][q]) % P for q in range(n1)] + [0] * m)
                # (b) f(J w) - g(w) = 0
                rows.append([Jm[wi][q] for q in range(n1)] + [(-sum(S[l][q] * Im[wi][q] for q in range(n1))) % P for l in range(m)])
                # (c) g(Jw) + g(tw) - c g(w) = 0
                rows.append([0] * n1 + [sum(S[l][q] * (Jm[wi][q] + Tm[wi][q] - c * Im[wi][q]) for q in range(n1)) % P for l in range(m)])
            for v in nullspace(rows, n): new.append(v[:n1])
        R, _ = rref(new) if new else ([], [])
        if len(R) == len(S): return len(S)
        S = R
def has_monomial(W, D):
    for d in range(D):
        if solve_coords(W, [int(i == d) for i in range(D)]) is not None: return True
    return False
def config(k, chains, r, D):
    """chains: list of (xi, j0, L); level k+1 rows I_j(xi), j0 <= j < j0+L; level k rows I_j(xi), j0 <= j <= j0+L.
    r: coefficient rows c_1..c_r at both levels."""
    om = [I(j, xi, D) for xi, j0, L in chains for j in range(j0, j0 + L)] + [coef(l, D) for l in range(1, r + 1)]
    z = [I(j, xi, D) for xi, j0, L in chains for j in range(j0, j0 + L + 1)] + [coef(l, D) for l in range(1, r + 1)]
    W = kernel_space(z, k, D); W1 = kernel_space(om, k + 1, D)
    return W, W1
if __name__ == '__main__':
    k0, k1 = int(sys.argv[2]), int(sys.argv[3])
    nodes = list(range(P))
    best = {}
    xmin = int(sys.argv[4]) if len(sys.argv) > 4 else 1; jmax = int(sys.argv[5]) if len(sys.argv) > 5 else 2
    for k in range(k0, k1 + 1):
        D = k + 1
        for nch in (1, 2):
            for js in itertools.product(range(0, jmax + 1), repeat=nch):
                for Ls in itertools.product(range(0, k), repeat=nch):
                    for r in range(0, 3):
                        if k - sum(Ls) - nch - r < xmin: continue
                        chains = [(xi, j0, L) for xi, j0, L in zip((3, 7), js, Ls)]
                        W, W1 = config(k, chains, r, D)
                        x, b = len(W), len(W1) - len(W)
                        if x < 1 or b not in (2, 3) or has_monomial(W, D): continue
                        cd = closure_dim(W, W1, D, nodes)
                        if cd is None: continue
                        kill = cd == len(W1)
                        print(k, chains, 'r=%d' % r, 'x=%d b=%d closure=%d' % (x, b, cd), 'KILLABLE' if kill else '', flush=True)
                        if kill: best[b] = max(best.get(b, 0), x)
    print('largest killable x by b:', best)
