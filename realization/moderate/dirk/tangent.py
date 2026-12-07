"""Tangent space of the variety of cores at an exact point modulo p.
Unknowns: A (lower triangle, optional zero entries), Pi, weights of the means, one value per node label.
Equations as in core.py.  Returns (nullity at fixed nodes, number of independent linear conditions on node velocities)."""
import numpy as np
def tangent(m, A, c, label, k, means, zero=((0, 0),), fixed_labels=(0,), M=None):
    p, f = m.p, m.f; n = len(c); L = max(label)+1; label = np.array(label); iv = m.iv
    fac = 1
    # Pi from the words
    W = [np.ones((1, n), dtype=np.int64)]
    for j in range(k): W.append(np.concatenate([(j+1)*f.mul(W[-1], A.T) % p, W[-1]*c % p]))
    X = np.concatenate(W); deg = np.concatenate([[j]*len(w) for j, w in enumerate(W)]); Q = np.zeros((len(X), k+1), dtype=np.int64); Q[np.arange(len(X)), deg] = 1
    assert f.rank(X) == n, 'E_k does not span'
    Pi = np.array([f.solve(X, Q[:, a]) for a in range(k+1)])
    ent = [(i, j) for i in range(n) for j in range(i+1) if (i, j) not in zero]; Ia = np.array([e[0] for e in ent]); Ja = np.array([e[1] for e in ent]); na = len(ent); ar = np.arange(na)
    NA = na+L; N = NA+(k+1)*n; sup = [np.nonzero(label == u)[0] for u in means]; N2 = N+sum(map(len, sup)); rows = []
    G = np.zeros((n, N2), dtype=np.int64); G[Ia, ar] = 1; G[np.arange(n), na+label] = p-1; rows.append(G)
    X = W[0]; dX = np.zeros((1, n, NA), dtype=np.int64)
    for j in range(k+1):
        l = len(X); G = np.zeros((l, k+1, N2), dtype=np.int64); G[:, :, :NA] = np.einsum('ab,lbm->lam', Pi, dX) % p
        for a in range(k+1): G[:, a, NA+a*n:NA+(a+1)*n] = X
        rows.append(G.reshape(-1, N2)); 
        # compress the equations
        if j < k:
            dA = np.einsum('ab,lbm->lam', A, dX) % p; dA[:, Ia, ar] += X[:, Ja]; dA = dA*(j+1) % p
            dC = dX*c[None, :, None] % p; dC[:, np.arange(n), na+label] = (dC[:, np.arange(n), na+label]+X) % p
            X = np.concatenate([(j+1)*f.mul(X, A.T) % p, X*c % p]); dX = np.concatenate([dA, dC])
    o = N
    for u, S in zip(means, sup):
        z = int(c[S[0]]); Iu = m.I(z, k+1); tgt = f.mul(Iu[None], Pi)[0]
        w = f.solve(np.concatenate([A[S].T, np.ones((1, len(S)), dtype=np.int64)]), np.concatenate([tgt, [1]])); assert w is not None, ('mean', u)
        row = np.zeros(n, dtype=np.int64); row[S] = w; G = np.zeros((n+1, N2), dtype=np.int64)
        G[Ja, ar] = row[Ia]
        for a in range(k+1): G[np.arange(n), NA+a*n+np.arange(n)] = -Iu[a] % p
        Ez = m.E(z, k+1); G[:n, na+u] = -f.mul(Ez[None], Pi)[0] % p
        for t, s in enumerate(S): G[:n, o+t] = A[s]; G[n, o+t] = 1
        rows.append(G); o += len(S)
    G = np.concatenate(rows) % p
    R = np.zeros((0, N2), dtype=np.int64)
    for a in range(0, len(G), 400): R = f.rref(np.concatenate([R, G[a:a+400]]))[0]
    free = [na+l for l in range(L) if l not in fixed_labels]; keep = [j for j in range(N2) if not na <= j < na+L]
    r_all = f.rank(R[:, keep+free]); r0 = f.rank(R[:, keep])
    return dict(unknowns=len(keep), nullity_fixed_nodes=len(keep)-r0, nodes=len(free), conditions_on_nodes=r_all-r0)
if __name__ == '__main__':
    import sys
    from coremod import M
    d = np.load(sys.argv[1]); m = M(int(d['p'])); A, c = d['A'], d['c']; k = int(sys.argv[2]); vals = []; lab = []
    for v in c:
        if v not in vals: vals.append(v)
        lab.append(vals.index(v))
    me = [l for l in range(1, len(vals)) if any(vals[l] == c[s] for s in map(int, sys.argv[3].split(',')))]
    print('labels', lab, 'means', me); print(tangent(m, A, c, lab, k, me))
