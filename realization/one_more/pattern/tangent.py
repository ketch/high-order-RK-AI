"""Dimension of the Zariski tangent space of the caterpillar conditions of order p at the known methods (double precision SVD, gap reported).
Unknowns: strictly lower A and b (c = A1).  python3 tangent.py"""
import itertools, sys, numpy as np, mpmath as mp
from methods_io import ALL
def jac(A, b, p):
    n = len(b); c = A.sum(1); one = np.ones(n)
    cols = {'': one}; rows = {'': b.copy()}
    for L in range(1, p):
        for w in map(''.join, itertools.product('AC', repeat=L)):
            cols[w] = A @ cols[w[1:]] if w[0] == 'A' else c*cols[w[1:]]
            rows[w] = rows[w[:-1]] @ A if w[-1] == 'A' else rows[w[:-1]]*c
    J = []; res = 0; il = np.tril_indices(n, -1)
    for L in range(p):
        for w in map(''.join, itertools.product('AC', repeat=L)):
            if len(w) and w[-1] == 'C' : continue      # A1 = C1: words ending in C equal words ending in A
            M = np.zeros((n, n)); dc = np.zeros(n)
            for i, l in enumerate(w):
                if l == 'A': M += np.outer(rows[w[:i]], cols[w[i+1:]])
                else: dc += rows[w[:i]]*cols[w[i+1:]]
            M += dc[:, None]                            # dc_i = sum_j dA_ij
            J.append(np.concatenate([M[il], cols[w]]))
    return np.array(J)
if __name__ == '__main__':
    for name, (p, f, dig) in ALL.items():
        A, b = f(); A = np.array(A, dtype=float); b = np.array(b, dtype=float)
        J = jac(A, b, p); J /= np.linalg.norm(J, axis=1)[:, None]; J /= np.maximum(np.linalg.norm(J, axis=0), 1e-8)
        s = np.linalg.svd(J, compute_uv=False); g = s[:-1]/np.maximum(s[1:], 1e-18)
        k = int(np.argmax(np.where(s[:-1] > 1e-13*s[0], g, 0)))+1 if s[-1] < 1e-10*s[0] else len(s)
        print(name, 'unknowns', J.shape[1], 'conditions', J.shape[0], 'rank', k, 'tangent dim', J.shape[1]-k, 'gap', s[k-1], s[k] if k < len(s) else None, flush=True)
