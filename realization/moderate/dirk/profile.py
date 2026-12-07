"""profile(m, A, c, k): table g[s][j] = number of independent functionals of order j (linear sense) on the first s stages."""
import numpy as np
def profile(m, A, c, k):
    p, f = m.p, m.f; n = len(c)
    # pairs (column, degree): words up to length j; store basis of the span of (column | polynomial coefficients)
    X = np.ones((1, n), dtype=np.int64); Q = np.zeros((1, k+1), dtype=np.int64); Q[0, 0] = 1; B = np.zeros((0, n+k+1), dtype=np.int64); tab = np.zeros((n+1, k+1), dtype=int)
    for j in range(k+1):
        B = f.rref(np.concatenate([B, np.concatenate([X, Q], 1)]))[0]
        for s in range(n+1):
            # U_s(j) = polynomials of combinations whose column vanishes on the first s stages
            N = f.null(B[:, :s].T) if s else np.eye(len(B), dtype=np.int64)
            tab[s, j] = j+1-(f.rank(f.mul(N, B[:, n:])) if len(N) else 0)
        if j < k:
            D = B; XX, QQ = D[:, :n], D[:, n:]
            JQ = np.zeros_like(QQ); JQ[:, 1:] = QQ[:, :-1]*np.array([m.iv(i+1) for i in range(k)]) % p; CQ = np.zeros_like(QQ); CQ[:, 1:] = QQ[:, :-1]
            X = np.concatenate([f.mul(XX, A.T), XX*c % p]); Q = np.concatenate([JQ, CQ])
    return tab
def show(tab, A, c, m):
    n, k1 = tab.shape; print('stage  node diag | functionals of order 0.. on the first s stages | useful orders')
    for s in range(1, n):
        u = [j for j in range(k1) if tab[s, j] > tab[s-1, j]]
        print('%3d %6d %s | %s | %s' % (s, c[s-1], 'impl' if A[s-1, s-1] else 'expl', ' '.join('%2d' % v for v in tab[s]), u))
if __name__ == '__main__':
    import sys
    from coremod import M
    d = np.load(sys.argv[1]); m = M(int(d['p'])); show(profile(m, d['A'], d['c'], int(sys.argv[2])), d['A'], d['c'], m)
