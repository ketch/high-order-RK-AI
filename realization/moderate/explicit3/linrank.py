"""Linear seeds near a given tableau: rank of the order conditions b w(A,C)1 (all words), and which nodes of zero-weight stages are free.
python3 linrank.py"""
import sys; sys.dont_write_bytecode = True
import numpy as np
def jac(A, b, p):
    """values and derivatives of b w(A,C) 1 for all words of length <= p-1; unknowns: strictly lower part of A, then b"""
    n = len(b); ix = [(i, j) for i in range(n) for j in range(i)]; m = len(ix); c = A.sum(1); dc = np.zeros((n, m))
    for k, (i, j) in enumerate(ix): dc[i, k] = 1
    W = [(np.ones(n), np.zeros((n, m)), 1.0)]; r = []; D = []
    for k in range(p):
        if k:
            X = []
            for x, d, g in W:
                y = A @ x; e = A @ d
                for q, (i, j) in enumerate(ix): e[i, q] += x[j]
                X += [(y, e, g/k), (c*x, c[:, None]*d + dc*x[:, None], g)]
            W = X
        for x, d, g in W: r.append(b @ x - g/(k+1)); D.append(np.concatenate([b @ d, x]))
    return np.array(r), np.array(D), ix
def rank(D, show=''):
    s = np.linalg.svd(D/np.maximum(np.linalg.norm(D, axis=1), 1e-30)[:, None], compute_uv=False); k = int(np.argmax(s[:-1]/s[1:]*(s[:-1] > 1e-12))); return int((s > 1e-9*s[0]).sum()), s
if __name__ == '__main__':
    from build import stepanov
    import mpmath as mp
    A, b = stepanov(); n = len(b); A = np.array([[float(x) for x in r]+[0]*(n-len(r)) for r in A]); b = np.array([float(x) for x in b]); r, D, ix = jac(A, b, 10); print("residual", abs(r).max()); c = A.sum(1)
    print("nodes", c.round(6).tolist()); print("weights", b.round(6).tolist()); k, s = rank(D); print("unknowns", D.shape[1], "rank", k, "singular values around", s[k-3:k+3])
    N = np.linalg.svd(D/np.maximum(np.linalg.norm(D, axis=1), 1e-30)[:, None])[2][k:]; P = np.array([N[:, [q for q, (i, j) in enumerate(ix) if i == l]].sum(1) for l in range(1, n)])
    u, t, _ = np.linalg.svd(P); print("tangent dimension", len(N), "rank on the nodes", t.round(6).tolist())
    for Z in ([1,2,3,4,5], [1,2,3,4,5,6,7], list(range(8, 15))): print("stages", [z+1 for z in Z], np.linalg.svd(P[[z-1 for z in Z]], compute_uv=False).round(6).tolist())
    print("weights b_2..b_8 in the tangent space:", np.linalg.svd(N[:, len(ix)+1:len(ix)+8], compute_uv=False).round(6).tolist())
