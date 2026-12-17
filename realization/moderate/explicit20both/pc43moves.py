"""pc43moves.py: the middle stages 22..26 of the 43-stage record are moves of order 10 from the left [N]: dims of U^L_9(m), U^L_10(m),
and W = J U^L_9(m-1) + (t - c_m) U^L_9(m-1) is contained in U^L_10(m) (largest distance printed)."""
from ends import *
import left as LF
f = '../../../search/solutions/s43_p19_realization_first.txt'; A, b, c = read(f, 43); _, cl = left_kernels(A, b, c, 43, 10, 21)
def U(j, m): return kernels([v[:43]+v[43:43+j+1] for v in cl[j-1]], 43, j, list(range(m)))
for m in range(22, 27):
    U9p = U(9, m-1); U10 = U(10, m); Wv = [LF.pad(w, 11) for w in LF.W([LF.pad(u, 11) for u in U9p], c[m-1])]
    Q = mp.matrix(U10); dist = max(mp.norm(mp.matrix(w) - Q.T*mp.lu_solve(Q*Q.T, Q*mp.matrix(w)))/mp.norm(mp.matrix(w)) for w in Wv)
    print("stage", m, "node", mp.nstr(c[m-1], 8), "dim U9", len(U(9, m)), "dim U10", len(U10), "W in U10 up to", mp.nstr(dist, 3))
