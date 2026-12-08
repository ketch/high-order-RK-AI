"""Small dense linear algebra for numpy object arrays of mpmath numbers (gmpy2 backend if present)."""
import numpy as np, mpmath as mp
def arr(a): return np.array([[mp.mpf(v) for v in r] for r in a], dtype=object) if np.ndim(a) == 2 else np.array([mp.mpf(v) for v in a], dtype=object)
def zeros(*s): z = np.empty(s, dtype=object); z.fill(mp.mpf(0)); return z
def solve(M, b):
    """square system, partial pivoting; b vector or matrix"""
    M = np.array(M, dtype=object); b = np.array(b, dtype=object); v = b.ndim == 1
    if v: b = b.reshape(-1, 1)
    n = len(M); assert M.shape == (n, n); X = np.concatenate([M, b], 1)
    for j in range(n):
        i = max(range(j, n), key=lambda i: abs(X[i, j])); assert abs(X[i, j]) > 0, 'singular'
        if i != j: X[[i, j]] = X[[j, i]]
        X[j] = X[j]/X[j, j]
        for l in range(n):
            if l != j and X[l, j] != 0: X[l] = X[l]-X[l, j]*X[j]
    return X[:, n] if v else X[:, n:]
def lstsq(M, b):
    """consistent overdetermined system M x = b with full column rank: normal equations; returns x, max residual"""
    M = np.array(M, dtype=object); b = np.array(b, dtype=object); x = solve(M.T@M, M.T@b); return x, max(abs(v) for v in np.atleast_1d(M@x-b).ravel())
def null(M, eps=None):
    """basis (rows) of the kernel of a full-row-rank matrix, by full pivoting"""
    X = np.array(M, dtype=object); m, n = X.shape; piv = []
    for r in range(m):
        i, j = max(((i, j) for i in range(r, m) for j in range(n) if j not in piv), key=lambda t: abs(X[t])); assert abs(X[i, j]) > mp.mpf(10)**(-mp.mp.dps//2), 'rank'
        if i != r: X[[i, r]] = X[[r, i]]
        X[r] = X[r]/X[r, j]; piv.append(j)
        for l in range(m):
            if l != r: X[l] = X[l]-X[l, j]*X[r]
    fr = [j for j in range(n) if j not in piv]; N = zeros(len(fr), n)
    for a, j in enumerate(fr):
        N[a, j] = mp.mpf(1)
        for r, q in enumerate(piv): N[a, q] = -X[r, j]
    return N
