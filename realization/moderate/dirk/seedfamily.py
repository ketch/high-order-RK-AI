"""Dimension of the family of 11-stage DIRK methods of classical order 10 at Zhang's method: rank of the Jacobian of all 1205
order conditions with respect to the entries of A (lower triangle) and b, in multiple precision."""
import numpy as np, mpmath as mp, sys, pickle
mp.mp.dps = 80
from seed10 import load
from mpla import zeros
M = mp.mpf; A, b = load(); s = 11
def allres(A, b, p=10):
    c = A.sum(1); one = np.array([M(1)]*s, dtype=object); size, vec, out = [], [], []
    for n in range(1, p+1):
        end = len(size); new = []
        def rec(rem, lo, v):
            if rem == 0: out.append(n*(b@v)-1); new.append(v); return
            for i in range(lo, end):
                if size[i] > rem: break
                rec(rem-size[i], i, v*vec[i])
        rec(n-1, 0, one)
        if n < p:
            for w in n*(np.array(new)@A.T): size.append(n); vec.append(w)
    return np.array(out, dtype=object)
ent = [(i, j) for i in range(s) for j in range(i+1)]; h = M(10)**-30; r0 = allres(A, b); print(len(r0), mp.nstr(max(abs(v) for v in r0), 3)); cols = []
rng = np.random.default_rng(0); C = np.array([[M(int(v)) for v in row] for row in rng.integers(-9, 10, (95, len(r0)))], dtype=object)
for i, j in ent: B = A.copy(); B[i, j] += h; cols.append(C@((allres(B, b)-r0)/h))
for i in range(s): d = b.copy(); d[i] += h; cols.append(C@((allres(A, d)-r0)/h))
J = np.array(cols, dtype=object).T
def rank(X, tol=M(10)**-18):
    X = X.copy(); r = 0; piv = []; cand = list(range(X.shape[1])); scale = [max(abs(v) for v in X[:, j])+M(10)**-60 for j in range(X.shape[1])]; X = X/np.array(scale, dtype=object); sizes = []
    while r < X.shape[0] and cand:
        v, i, j = max((abs(X[i, j]), i, j) for i in range(r, X.shape[0]) for j in cand); sizes.append(float(v))
        if v < tol: break
        X[[r, i]] = X[[i, r]]; X[r] = X[r]/X[r, j]; cand.remove(j)
        for l in range(r+1, X.shape[0]): X[l] = X[l]-X[l, j]*X[r]
        r += 1
    return r, sizes
r, sz = rank(J); print('unknowns', J.shape[1], 'rank', r, 'nullity', J.shape[1]-r, 'last pivots', ['%.0e' % v for v in sz[-5:]])
# nodes: conditions on node velocities
R = zeros(11, J.shape[1])
for q, (i, j) in enumerate(ent): R[i, q] = M(1)
r2, sz2 = rank(np.concatenate([J, R])); print('independent node velocities', r2-r, 'of 11', ['%.0e' % v for v in sz2[-4:]])
