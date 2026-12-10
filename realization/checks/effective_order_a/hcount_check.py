import numpy as np, scipy.linalg as sl
from effv import *
print("n | dim h_{n-1} | max |D L x| for x in h_{n-1} | dim h_n | dim of D-kernel in R^{T_n}")
for n in range(3, 10):
    T = trees_of(n); U = trees_of(n-1)
    L = np.zeros((len(T), len(U))); ti = {t:i for i,t in enumerate(T)}; ui = {u:i for i,u in enumerate(U)}
    for i, t in enumerate(T):
        for P, R in proper_cuts(t):
            if P == ((),) and order(R) == n-1: L[i, ui[R]] += 1
            if len(P) == 1 and order(P[0]) == n-1 and R == (): L[i, ui[P[0]]] -= 1
    def Dmat(rows_trees, idx, m):   # D(v) f = f([v]) + f(v o .) for |v| = m-1
        V = trees_of(m-1); D = np.zeros((len(V), len(rows_trees)))
        for k, v in enumerate(V):
            D[k, idx[(v,)]] += 1; D[k, idx[tuple(sorted(v+((),)))]] += 1
        return D
    Dx = Dmat(U, ui, n-1)      # defect constraints on beta(n-1)  (|v| = n-2)
    H = sl.null_space(Dx)      # h_{n-1}
    Dr = Dmat(T, ti, n)        # defect functionals on equations (|v| = n-1)
    print(n, H.shape[1], "%.1e" % (np.abs(Dr @ L @ H).max() if H.shape[1] else 0), len(T)-np.linalg.matrix_rank(Dr), len(T)-np.linalg.matrix_rank(Dr))
