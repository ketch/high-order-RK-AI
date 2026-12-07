"""The construction in the proof of claim (1) (Lemma 2', levels, Theorems 4 to 7), written from the statements only.
A functional nu on P_j is the array (nu(1), nu(t), ..., nu(t^j))."""
import numpy as np
from fld import Field

class Sys:
    """stages (A, c) and a list of known rows (row, order, functional)"""
    def __init__(s, F, gam):
        s.F = F; s.g = gam; s.A = []; s.c = []; s.rows = []
    @property
    def n(s): return len(s.c)
    def pad(s, r): return np.concatenate([r, s.F.zeros(s.n - len(r))]) if len(r) < s.n else r
    def Amat(s):
        M = s.F.zeros(s.n, s.n)
        for i, r in enumerate(s.A): M[i, :len(r)] = r
        return M
    def add_raw(s, old, diag):
        """stage with entries old (on the older stages) and diagonal entry diag"""
        F = s.F; assert len(old) == s.n
        s.A.append(np.concatenate([old, F.arr([diag])])); c = F.red(F.red(old).sum() + diag) if len(old) else diag
        s.c.append(c); return c
    def fun_matrix(s, j):
        R = [(s.pad(r), nu[:j + 1]) for r, o, nu in s.rows if o >= j]
        F = s.F
        if not R: return F.zeros(0, s.n), F.zeros(0, j + 1)
        return np.array([a for a, _ in R]), np.array([b for _, b in R])
    def U(s, j): return s.F.null(s.fun_matrix(j)[1])       # polynomials (rows), coefficients of 1..t^j
    def row(s, mu, generic=False):
        """a known row of order j = len(mu)-1 with functional mu; generic: plus a random null row"""
        F = s.F; R, N = s.fun_matrix(len(mu) - 1)
        if len(R) == 0: assert all(x == 0 for x in mu); return F.zeros(s.n)
        a = F.solve(N.T, mu)
        if generic:
            Z = F.null(N.T)
            if len(Z): a = F.red(a + F.dot(F.rvec(len(Z)), Z))
        return F.dot(a, R)
    def newnode(s):
        while True:
            x = s.F.rnd()
            if x not in s.c and x != 0: return x
    def add(s, nu, x, kap, generic=False, g=None):
        """Lemma 2'.  Returns False if z = 0."""
        F = s.F; j = len(nu) - 1; n = s.n
        J = F.arr([F.red(nu[d + 1] * F.num(1, d + 1)) for d in range(j)])
        gf = F.red(J - F.red(kap * nu[:j])); mf = F.red(F.red(x * nu[:j]) - nu[1:])
        mp = s.row(mf, generic)
        if g is None: g = s.row(gf)
        m = F.zeros(n)
        for i in range(n):
            if mp[i] != 0:
                m[i] = F.red(mp[i] * F.inv(F.red(s.c[i] - x)))
        z = F.red(nu[0] + m.sum())
        if z == 0: return False
        old = F.red(F.red(g + (F.dot(m, s.Amat()) if n else m) - F.red(kap * m)) * F.inv(z))
        c = s.add_raw(old, kap); assert c == x, "row sum"
        s.rows.append((np.concatenate([F.red(-m), F.arr([z])]), j, nu)); return True

def mulJ(F, Y):      # rows = polynomials in P_k -> P_{k+1}
    k = Y.shape[1]; R = F.zeros(len(Y), k + 1)
    for d in range(k): R[:, d + 1] = F.red(Y[:, d] * F.num(1, d + 1))
    return R
def mult(F, Y):
    R = F.zeros(len(Y), Y.shape[1] + 1); R[:, 1:] = Y; return R
def ext(F, Y):
    R = F.zeros(len(Y), Y.shape[1] + 1); R[:, :-1] = Y; return R
def S_x(F, Y, x, gam):
    return np.concatenate([F.red(mulJ(F, Y) - F.red(gam * ext(F, Y))), F.red(mult(F, Y) - F.red(x * ext(F, Y)))])

def level(S, k, ndouble, log=None, generic=False):
    """single stages of order k until dim U(k) = ndouble, then ndouble double stages of order k+1"""
    F = S.F; assert len(S.U(k - 1)) == 0
    ns = 0
    while True:
        d = len(S.U(k))
        if d == ndouble: break
        assert d > ndouble
        assert S.add(F.rvec(k + 1), S.newnode(), S.g, generic), "z=0 at a single stage"
        assert len(S.U(k)) == d - 1; ns += 1
    for i in range(ndouble):
        Y = S.U(k); a = len(Y); x = S.newnode(); M = S_x(F, Y, x, S.g)
        assert F.rank(M) == 2 * a
        N = F.null(M); assert len(N) == k + 2 - 2 * a
        nu = F.dot(F.rvec(len(N)), N)
        assert any(v != 0 for v in F.dot(Y, nu[:-1]))
        assert S.add(nu, x, S.g), "z=0 at a double stage"
        assert len(S.U(k)) == a - 1
    assert len(S.U(k)) == 0
    if log is not None: log.append((k, ns, ndouble))

def first(F, gam):
    S = Sys(F, gam); S.add_raw(F.zeros(0), gam); S.rows.append((F.arr([F.num(1)]), 1, F.arr([F.num(1), gam]))); return S

def system(F, gam, k):
    """Theorem 4: linear sense, admissible at k"""
    S = first(F, gam)
    if k == 0: return S
    for i in range(1, k): level(S, i, (i + 1) // 2, generic=True)
    level(S, k, 0, generic=True)
    N = (k + 1)**2 // 4 + k; assert S.n == N, (S.n, N)
    return S

def dense(F, gam, n):
    """Theorem 5: (Sys, B), B[d] = row for the coefficient of t^d, d < n;  Y = y0 + sum_d t^(d+1)/(d+1) B[d] k"""
    if n == 1:
        S = first(F, gam); return S, F.arr([F.num(1)]).reshape(1, 1)
    if n == 2:
        S = first(F, gam); level(S, 1, 0); K = 1
    else:
        K = n - 1; q = (n + 1) // 2 - 1
        S, B = dense(F, gam, q); S.rows = []; n0 = S.n
        for i in range(q + 1):
            x = S.newnode(); n1 = S.n
            Yx, dYx = evalY(F, B, x)
            old = np.concatenate([F.red(Yx - F.red(gam * dYx)), F.zeros(n1 - n0)])
            c = S.add_raw(old, gam); assert c == x
            e = F.zeros(n1 + 1); e[n1] = F.num(1)
            S.rows.append((e, q, powers(F, x, q)))
        for k in range(q + 1, K): level(S, k, (k + 1) // 2)
        level(S, K, 0)
    I = F.zeros(K + 1, K + 1)
    for d in range(K + 1): I[d, d] = F.num(1)
    return S, np.array([S.row(I[d]) for d in range(K + 1)])

def powers(F, x, j):
    r = [F.num(1)]
    for _ in range(j): r.append(F.red(r[-1] * x))
    return F.arr(r)
def evalY(F, B, x):
    n = len(B); p = powers(F, x, n)
    return F.dot(F.arr([F.red(p[d + 1] * F.num(1, d + 1)) for d in range(n)]), B), F.dot(p[:n], B)

def pmul(F, a, b):
    r = F.zeros(len(a) + len(b) - 1)
    for i, u in enumerate(a):
        if u != 0: r[i:i + len(b)] = F.red(r[i:i + len(b)] + F.red(u * b))
    return r
def peval(F, a, x):
    v = F.num(0)
    for u in a[::-1]: v = F.red(v * x + u)
    return v
def pint01(F, a): return F.red(sum((F.red(u * F.num(1, d + 1)) for d, u in enumerate(a)), F.num(0)))

def method(F, gam, p, n=None, e=None):
    """Theorems 6 and 7.  Returns A, b, info"""
    if n is None: n = (p - 1) // 2; e = p // 2 - 1
    assert n + e + 2 == p
    S, B = dense(F, gam, n); s0 = S.n
    T = system(F, gam, e); n2 = T.n; At = T.Amat(); ct = F.arr(T.c)
    one = F.num(1)
    while True:
        xs = []
        while len(xs) < n + 1:
            x = F.rnd()
            if x not in xs and F.red(one - x) not in T.c: xs.append(x)
        pi = F.arr([one])
        for x in xs: pi = pmul(F, pi, F.arr([F.red(-x), one]))
        # psi(t^d) = int pi(t) (1-t)^d dt
        om = F.arr([one, F.red(-one)]); w = F.arr([one]); Om = []
        for d in range(e + 1): Om.append(w); w = pmul(F, w, om)
        psi = F.arr([pint01(F, pmul(F, pi, Om[d])) for d in range(e + 1)])
        rho = T.row(psi, generic=True)
        if all(r != 0 for r in rho): break
    Bt = np.array([T.row(F.arr([F.num(int(d == i)) for i in range(e + 1)])) for d in range(e + 1)])   # rows for coefficient of t^d
    rev = np.arange(n2)[::-1]
    A2 = At.T[rev][:, rev]; X2 = F.red(one - ct)[rev]; rho2 = rho[rev]; Bt2 = Bt[:, rev]
    def ycol(a): return F.dot(F.arr([pint01(F, pmul(F, a, Om[d])) for d in range(e + 1)]), Bt2)
    N = s0 + n + 1 + n2; A = F.zeros(N, N); A[:s0, :s0] = S.Amat()
    G = F.zeros(n + 1, N)                                            # G_i as rows acting on k
    for i, x in enumerate(xs):
        s = s0 + i; Yx, dYx = evalY(F, B, x)
        G[i, :s0] = F.red(-dYx); G[i, s] = one
        A[s, :s0] = Yx; A[s] = F.red(A[s] + F.red(gam * G[i]))
    L = []                                                           # Lagrange polynomials
    for i, x in enumerate(xs):
        l = F.arr([one])
        for k, u in enumerate(xs):
            if k != i: l = F.red(pmul(F, l, F.arr([F.red(-u), one])) * F.inv(F.red(x - u)))
        L.append(l)
    yc = []
    for l in L:
        Jl = mulJ(F, l.reshape(1, -1))[0]; yc.append(ycol(F.red(Jl - F.red(gam * ext(F, l.reshape(1, -1))[0]))))
    G2 = F.zeros(n2, N)
    for r in range(n2):
        s = s0 + n + 1 + r; X = X2[r]; z = F.red(rho2[r] * F.inv(peval(F, pi, X)))
        Yx, dYx = evalY(F, B, X)
        Hpi = F.dot(F.arr([peval(F, l, X) for l in L]), G)
        G2[r, :s0] = F.red(-dYx); G2[r, s] = one; G2[r] = F.red(F.red(G2[r] - Hpi) * z)
        wr = F.red(F.dot(F.arr([yc[i][r] for i in range(n + 1)]), G) + F.red(F.red(gam * z) * Hpi))
        wr = F.red(wr + F.dot(A2[r], G2))
        A[s, :s0] = Yx; A[s] = F.red(A[s] + F.red(wr * F.inv(z)))
    Y1, _ = evalY(F, B, one); b = F.zeros(N); b[:s0] = Y1
    b = F.red(b + F.dot(F.arr([pint01(F, l) for l in L]), G)); b = F.red(b + F.red(G2.sum(axis=0)))
    return A, b, dict(p=p, n=n, e=e, s0=s0, n2=n2, N=N)
