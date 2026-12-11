"""Exact linear algebra and polynomial root finding modulo the prime P (numba)."""
import numpy as np
from numba import njit

P = 2147483579  # prime < 2^31; products of two residues fit in int64


@njit(cache=True)
def powmod(a, e):
    a %= P
    r = 1
    while e > 0:
        if e & 1:
            r = (r * a) % P
        a = (a * a) % P
        e >>= 1
    return r


@njit(cache=True)
def inv(a):
    return powmod(a, P - 2)


@njit(cache=True)
def rref(M0):
    """Reduced row echelon form modulo P. Returns (R, pivots, rank)."""
    M = M0.copy() % P
    nr, nc = M.shape
    piv = np.empty(min(nr, nc), dtype=np.int64)
    r = 0
    for c in range(nc):
        if r == nr:
            break
        p = -1
        for i in range(r, nr):
            if M[i, c] != 0:
                p = i
                break
        if p < 0:
            continue
        if p != r:
            for j in range(nc):
                t = M[r, j]; M[r, j] = M[p, j]; M[p, j] = t
        iv = inv(M[r, c])
        for j in range(nc):
            M[r, j] = (M[r, j] * iv) % P
        for i in range(nr):
            if i != r and M[i, c] != 0:
                f = M[i, c]
                for j in range(nc):
                    M[i, j] = (M[i, j] - f * M[r, j]) % P
        piv[r] = c
        r += 1
    return M[:r], piv[:r], r


@njit(cache=True)
def rank(M):
    if M.shape[0] == 0 or M.shape[1] == 0:
        return 0
    return rref(M)[2]


@njit(cache=True)
def nullspace(M, ncols):
    """Basis (rows) of {x : M x = 0}, x of length ncols."""
    if M.shape[0] == 0:
        return np.eye(ncols, dtype=np.int64)
    R, piv, r = rref(M)
    ispiv = np.zeros(ncols, dtype=np.bool_)
    for a in range(r):
        ispiv[piv[a]] = True
    nfree = ncols - r
    N = np.zeros((nfree, ncols), dtype=np.int64)
    b = 0
    for f in range(ncols):
        if ispiv[f]:
            continue
        N[b, f] = 1
        for a in range(r):
            N[b, piv[a]] = (P - R[a, f]) % P
        b += 1
    return N


@njit(cache=True)
def matmul(A, B):
    n, m = A.shape
    m2, q = B.shape
    out = np.zeros((n, q), dtype=np.int64)
    for i in range(n):
        for l in range(m):
            a = A[i, l]
            if a == 0:
                continue
            for j in range(q):
                out[i, j] = (out[i, j] + a * B[l, j]) % P
    return out


@njit(cache=True)
def matvec(A, v):
    n, m = A.shape
    out = np.zeros(n, dtype=np.int64)
    for i in range(n):
        s = 0
        for l in range(m):
            s = (s + A[i, l] * v[l]) % P
        out[i] = s
    return out


@njit(cache=True)
def solve(A, b):
    """One solution x of A x = b (mod P), or (x, False) if none."""
    nr, nc = A.shape
    Ab = np.zeros((nr, nc + 1), dtype=np.int64)
    Ab[:, :nc] = A % P
    Ab[:, nc] = b % P
    R, piv, r = rref(Ab)
    x = np.zeros(nc, dtype=np.int64)
    for a in range(r):
        if piv[a] == nc:
            return x, False
        x[piv[a]] = R[a, nc]
    return x, True


@njit(cache=True)
def det(M0):
    M = M0.copy() % P
    n = M.shape[0]
    d = 1
    for c in range(n):
        p = -1
        for i in range(c, n):
            if M[i, c] != 0:
                p = i
                break
        if p < 0:
            return 0
        if p != c:
            for j in range(n):
                t = M[c, j]; M[c, j] = M[p, j]; M[p, j] = t
            d = (P - d) % P
        d = (d * M[c, c]) % P
        iv = inv(M[c, c])
        for i in range(c + 1, n):
            if M[i, c] != 0:
                f = (M[i, c] * iv) % P
                for j in range(c, n):
                    M[i, j] = (M[i, j] - f * M[c, j]) % P
    return d


# ---------------- polynomials over F_P (coefficient arrays, low degree first) ----------------

@njit(cache=True)
def ptrim(a):
    n = a.shape[0]
    while n > 0 and a[n - 1] == 0:
        n -= 1
    return a[:n].copy()


@njit(cache=True)
def pmod(a, f):
    a = ptrim(a % P)
    df = f.shape[0] - 1
    if a.shape[0] - 1 < df:
        return a
    ivl = inv(f[df])
    a = a.copy()
    for i in range(a.shape[0] - 1, df - 1, -1):
        q = (a[i] * ivl) % P
        if q != 0:
            for j in range(df + 1):
                a[i - df + j] = (a[i - df + j] - q * f[j]) % P
    return ptrim(a[:df])


@njit(cache=True)
def pmulmod(a, b, f):
    if a.shape[0] == 0 or b.shape[0] == 0:
        return np.zeros(0, dtype=np.int64)
    out = np.zeros(a.shape[0] + b.shape[0] - 1, dtype=np.int64)
    for i in range(a.shape[0]):
        if a[i] == 0:
            continue
        for j in range(b.shape[0]):
            out[i + j] = (out[i + j] + a[i] * b[j]) % P
    return pmod(out, f)


@njit(cache=True)
def ppowmod(base, e, f):
    r = np.ones(1, dtype=np.int64)
    b = pmod(base, f)
    while e > 0:
        if e & 1:
            r = pmulmod(r, b, f)
        b = pmulmod(b, b, f)
        e >>= 1
    return r


@njit(cache=True)
def pgcd(a, b):
    a = ptrim(a % P)
    b = ptrim(b % P)
    while b.shape[0] > 0:
        a, b = b, pmod(a, b)
    if a.shape[0] > 0:
        iv = inv(a[a.shape[0] - 1])
        a = (a * iv) % P
    return a


def roots(f, rng):
    """All roots in F_P of the polynomial f (np int64 array, low degree first)."""
    f = ptrim(np.asarray(f, dtype=np.int64) % P)
    if f.shape[0] <= 1:
        return []
    x = np.array([0, 1], dtype=np.int64)
    xp = ppowmod(x, P, f)
    g = xp.copy()
    if g.shape[0] < 2:
        g = np.concatenate([g, np.zeros(2 - g.shape[0], dtype=np.int64)])
    g[1] = (g[1] - 1) % P
    g = pgcd(f, g)  # product of distinct linear factors
    out = []
    _split(g, rng, out)
    return sorted(set(int(r) for r in out))


def _split(g, rng, out):
    d = g.shape[0] - 1
    if d <= 0:
        return
    if d == 1:
        out.append(int((-g[0] * inv(g[1])) % P))
        return
    while True:
        a = int(rng.integers(0, P))
        h = ppowmod(np.array([a, 1], dtype=np.int64), (P - 1) // 2, g)
        h = h.copy()
        if h.shape[0] == 0:
            continue
        h[0] = (h[0] - 1) % P
        q = pgcd(g, h)
        if 0 < q.shape[0] - 1 < d:
            _split(q, rng, out)
            # g / q
            _split(_pdiv(g, q), rng, out)
            return


def _pdiv(a, b):
    a = [int(v) for v in a]
    b = [int(v) for v in b]
    db = len(b) - 1
    ivl = pow(b[-1], P - 2, P)
    q = [0] * (len(a) - db)
    for i in range(len(a) - 1, db - 1, -1):
        c = a[i] * ivl % P
        q[i - db] = c
        for j in range(db + 1):
            a[i - db + j] = (a[i - db + j] - c * b[j]) % P
    return np.array(q, dtype=np.int64)


def interpolate(xs, ys):
    """Coefficients of the polynomial through (xs, ys) mod P (Newton form, Python ints)."""
    n = len(xs)
    coef = [int(y) % P for y in ys]
    for j in range(1, n):
        for i in range(n - 1, j - 1, -1):
            coef[i] = (coef[i] - coef[i - 1]) * pow((xs[i] - xs[i - j]) % P, P - 2, P) % P
    # expand Newton form
    poly = [0] * n
    for i in range(n - 1, -1, -1):
        # poly = poly * (x - xs[i]) + coef[i]
        new = [0] * n
        for d in range(n - 1):
            new[d + 1] = (new[d + 1] + poly[d]) % P
            new[d] = (new[d] - xs[i] * poly[d]) % P
        new[0] = (new[0] + coef[i]) % P
        poly = new
    return np.array(poly, dtype=np.int64)
