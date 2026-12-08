"""Dimension of the family of DIRK methods of LINEAR order p (all words in A, C) at given methods, and its rank on the nodes; multiple precision.
Conditions on the nodes = (nodes after the first) - (rank on nodes)."""
import numpy as np, mpmath as mp, sys
mp.mp.dps = 60; M = mp.mpf
def rankrows(R, tol):
    """row echelon with full pivoting; returns pivots (columns), reduced rows, last accepted and first rejected pivot"""
    X = np.array(R, dtype=object); piv = []; last = None; m, n = X.shape
    for r in range(min(m, n)):
        F = np.array([[float(abs(v)) for v in row] for row in X[r:]]); F[:, piv] = 0; i, j = np.unravel_index(np.argmax(F), F.shape); i += r
        if abs(X[i, j]) < tol: return piv, X[:r], last, abs(X[i, j])
        if i != r: X[[i, r]] = X[[r, i]]
        last = abs(X[r, j]); X[r] = X[r]/X[r, j]
        for l in range(m):
            if l != r and X[l, j] != 0: X[l] = X[l]-X[l, j]*X[r]
        piv.append(j)
    return piv, X[:len(piv)], last, 0
def analyze(A, b, p, name, zero=((0, 0),)):
    s = len(b); I, J = np.tril_indices(s); keep = [q for q in range(len(I)) if (I[q], J[q]) not in zero]; I, J = I[keep], J[keep]; c = A.sum(1); one = np.array([M(1)]*s, dtype=object); cols = {'': one}; rw = {'': b}; order = ['']
    for l in range(p-1):
        for w in [w for w in order if len(w) == l]:
            for x in 'AC': cols[x+w] = A@cols[w] if x == 'A' else c*cols[w]; order.append(x+w)
        for w in [w for w in list(rw) if len(w) == l]: rw[w+'A'] = rw[w]@A; rw[w+'C'] = rw[w]*c
    rng = np.random.default_rng(0); n = len(I)+s; m = n+8; R = np.array([[M(0)]*n for _ in range(m)], dtype=object)
    for w in order:
        G = np.array([[M(0)]*s for _ in range(s)], dtype=object)
        for i, x in enumerate(w):
            u, v = rw[w[:i]], cols[w[i+1:]]; G = G+(np.outer(u, v) if x == 'A' else np.outer(u*v, one))
        g = np.concatenate([G[I, J], cols[w]]); z = max(abs(t) for t in g); g = g/z; R = R+np.outer(np.array([M(int(t)) for t in rng.integers(-9, 10, m)], dtype=object), g)
    piv, X, la, re = rankrows(R, M(10)**-25); d = n-len(piv); fr = [j for j in range(n) if j not in piv]; N = np.array([[M(0)]*n for _ in fr], dtype=object)
    for a, j in enumerate(fr):
        N[a, j] = M(1)
        for r, q in enumerate(piv): N[a, q] = -X[r, j]
    C = np.array([[M(0)]*n for _ in range(s)], dtype=object)
    for q, i in enumerate(I): C[i, q] = M(1)
    D = N@C.T; p2, _, l2, r2 = rankrows(D, M(10)**-20); print(name, '| linear order', p, 'stages', s, '| family dimension', d, '(pivots %s / %s)' % (mp.nstr(la, 2), mp.nstr(re, 2)), '| rank on nodes', len(p2), '(%s / %s)' % (mp.nstr(l2, 2), mp.nstr(r2, 2)), flush=True)
    return N, D
if __name__ == '__main__':
    from endblock import word8, grid; gg = [4, 3, 2, 7, 1, 6]; K = 9
    def sn(l): Y = grid(K, (l,)); return np.array([M(0), *[Y[i]/Y[8] for i in gg], M(1)], dtype=object)
    l = mp.findroot(lambda l: word8(sn(l), False)*10**9, (M('-.03852177085'), M('-.038521770855')), tol=M(10)**(-2*mp.mp.dps+30), verify=False); Dg, A, w = word8(sn(l)); print('diag', [mp.nstr(A[i, i], 4) for i in range(8)]); analyze(A, w, 8, 'Zhang linear 8')
    from endblock20 import refine33, word9; u = refine33(False); A, b, Y, z = word9(u); print('diag', [mp.nstr(A[i, i], 4) for i in range(10)]); analyze(A, b, 9, 'Zhang linear 9')
    if len(sys.argv) > 1: from seed10 import load; A, b = load(); print('diag', [mp.nstr(A[i, i], 4) for i in range(11)]); analyze(A, b, 10, 'Zhang 10')
