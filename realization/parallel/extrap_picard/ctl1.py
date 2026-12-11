"""Positive controls: GBS(2,...,2r) with free b has order 2r; truncated GBS has order 2r-1; GBS at order 2r+1 fails."""
import skel, numpy as np, time
from fractions import Fraction as Fr
for r in range(2, 7):
    p = 2 * r
    T = skel.trees_upto(p + 1)
    full = [('mid', Fr(1, n), n - 1) for n in range(2, p + 1, 2)]
    trunc = full[:-1] + [('mid', Fr(1, p), p - 2)]
    for name, ch, order in [('GBS', full, p), ('GBS', full, p + 1), ('trunc', trunc, p - 1), ('trunc', trunc, p)]:
        A, _ = skel.build_A(ch)
        TT = [t for t in T if t[0] <= order]
        M = np.concatenate([skel.phi_mod(A, TT), skel.rhs_mod(TT)[:, None]], axis=1)
        r1, ok = skel.feasible(M, range(len(A)))
        P = skel.project(M, len(A) + 10)
        r1p, okp = skel.feasible(P, range(len(A)))
        print(f'r={r} {name} s={len(A)} order {order}: rank {r1} feasible {ok} | projected rank {r1p} feasible {okp}')
