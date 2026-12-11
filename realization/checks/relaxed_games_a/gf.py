"""Independent linear algebra over F_q for checker A of realization/relaxed_games (pure Python, no numba,
does not import any of the author's code).

Polynomials of degree <= k are coefficient lists of length k+1 (index i = coefficient of t^i).
A subspace is a list of row vectors in reduced row echelon form.
"""


def inv(a, q):
    a %= q
    assert a != 0, "inverse of 0"
    return pow(a, q - 2, q)


def rref(rows, q):
    """reduced row echelon basis of span(rows) over F_q (list of lists)."""
    M = [[v % q for v in r] for r in rows]
    if not M:
        return []
    n = len(M[0])
    out = []
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, len(M)):
            if M[i][c]:
                piv = i
                break
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        a = inv(M[r][c], q)
        M[r] = [v * a % q for v in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c]:
                f = M[i][c]
                M[i] = [(vi - f * vr) % q for vi, vr in zip(M[i], M[r])]
        r += 1
        if r == len(M):
            break
    return [row for row in M[:r]]


def rank(rows, q):
    return len(rref(rows, q))


def nullspace(rows, n, q):
    """basis of {v in F_q^n : row . v = 0 for all rows}."""
    R = rref(rows, q) if rows else []
    pivs = []
    for row in R:
        for c in range(n):
            if row[c]:
                pivs.append(c)
                break
    free = [c for c in range(n) if c not in pivs]
    out = []
    for f in free:
        v = [0] * n
        v[f] = 1
        for row, p in zip(R, pivs):
            v[p] = (-row[f]) % q
        out.append(v)
    return out


def dot(a, b, q):
    return sum(x * y for x, y in zip(a, b)) % q


def in_span(B, v, q):
    return rank(B + [v], q) == rank(B, q)


def Jop(f, q):
    """integration from 0: coefficient i -> i+1, divided by i+1 (length kept; top coefficient must be 0)."""
    n = len(f)
    assert f[n - 1] % q == 0, "J would leave P_k"
    g = [0] * n
    for i in range(n - 1):
        if f[i]:
            g[i + 1] = f[i] * inv(i + 1, q) % q
    return g


def tmul(f, q, x=0):
    """(t - x) f."""
    n = len(f)
    assert f[n - 1] % q == 0, "t would leave P_k"
    g = [0] * n
    for i in range(n - 1):
        g[i + 1] = (g[i + 1] + f[i]) % q
        g[i] = (g[i] - x * f[i]) % q
    return g


def deriv(f, q):
    n = len(f)
    g = [0] * n
    for i in range(1, n):
        g[i - 1] = i * f[i] % q
    return g


def deg_le(f, d):
    return all(c == 0 for c in f[d + 1:])


def intersect_ker(B, nu, q):
    """span(B) cap ker(nu)."""
    vals = [dot(b, nu, q) for b in B]
    idx = next((i for i, v in enumerate(vals) if v), None)
    if idx is None:
        return list(B)
    a = inv(vals[idx], q)
    rows = []
    for i, b in enumerate(B):
        if i == idx:
            continue
        f = vals[i] * a % q
        rows.append([(bi - f * bj) % q for bi, bj in zip(b, B[idx])])
    return rref(rows, q)


def intersect(B1, B2, n, q):
    """span(B1) cap span(B2) via annihilators."""
    A1 = nullspace(B1, n, q) if B1 else [[1 if i == j else 0 for i in range(n)] for j in range(n)]
    A2 = nullspace(B2, n, q) if B2 else [[1 if i == j else 0 for i in range(n)] for j in range(n)]
    if not B1 or not B2:
        return []
    return nullspace(A1 + A2, n, q)
