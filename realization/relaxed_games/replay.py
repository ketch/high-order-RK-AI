"""Replay saved plays (sample.py *_best.json) exactly over F_q and print their structure.

usage: python3 replay.py file_best.json [index]
Checks every move (distinct nodes; nu kills W_x(H) and not U_H; nu supported on P_H), U_k = 0 at the end and the d-sequence.
Prints per stage: node x, order H, levels cut [L, H], slack u_j - dim W_x(j) at the levels cut, whether x is special
(dim W_x(j) below its generic value) at some cut level, and u, v (v_j = dim Delta(U_j)) after the stage.
"""
import sys
import json
import numpy as np
from engine import State, wmat, rank_mod

sys.argv += [] if len(sys.argv) > 2 else ['0']
Z = json.load(open(sys.argv[1]))
k, q = Z['k'], Z['q']
idx = int(sys.argv[2])
from delta import dim_delta

play = Z['plays'][idx]
S = State(k, q)
assert play[0][0] == 0
for n, (x, H, nu) in enumerate(play):
    nu = np.array(nu, np.int64)
    assert not np.any(nu[H + 1:]), "functional not supported on P_H"
    assert x not in S.used, "repeated node"
    D = S.D()
    if H >= 1 and S.u[H - 1] > 0:
        W = wmat(S.Ub, S.u, H, x, k, q, S.invs)
        assert not np.any((W @ nu) % q), "nu does not kill W_x(H)"
    u0 = S.u.copy()
    L = S.apply(x, H, nu)
    S.check_closure()
    sl = [int(u0[j] - D[j, x]) for j in range(L, H + 1)]
    spec = [j for j in range(L, H + 1) if j >= 1 and D[j, x] < D[j, 1:].max()]
    v = [dim_delta(S, j, 1) for j in range(k + 1)]
    print('stage %2d node %2d order %d cut [%d,%d] slack %s special at %s  u %s  v %s' % (n + 1, x, H, L, H, sl, spec, S.u.tolist(), v))
assert S.u[k] == 0
print('d =', S.d(), ' stages', len(play), ' (claimed d_k = %d)' % Z['d_k'])
assert S.d()[k] == Z['d_k']
