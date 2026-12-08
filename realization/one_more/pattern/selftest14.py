"""Every functional of the halves in join14np.py is tested against JU_{j-1}+(t-x)U_{j-1} before it was added; asserts."""
import numpy as np, join14np as Q
rng = np.random.default_rng(3)
for trial in range(5):
    y = Q.start(rng)
    for opt in (0, 1):
        o, e = Q.half(y[:6], opt); assert [o.U(j).shape[0] for j in range(4, 8)] == [0, 0, 2, 5]
        for k, (j, g) in enumerate(o.F):
            if k < 2: continue
            p = Q.O(y[0]); p.F = o.F[:k]; u = p.U(j-1)
            if len(u): v = abs(np.vstack([Q.Jm(u), Q.Tm(u, o.nodes[k])])@g).max(); assert v < 1e-8, (trial, opt, j, v)
        M = np.array([g[:6] for q, g in o.F if q >= 6]); s = np.linalg.svd(M, compute_uv=False); u6 = o.U(6); u7 = o.U(7)
        S = np.vstack([np.hstack([u6, np.zeros((2, 1))]), Q.Tm(u6, 0), Q.Jm(u6)]); assert np.linalg.matrix_rank(S, 1e-8) == 5 and abs(S-S@u7.T@u7).max() < 1e-8
print('passed: all functionals admissible; U_7 = U_6 + tU_6 + JU_6 (dimension 5)')
