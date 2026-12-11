"""Over F_q: at the second special stage of a saved play, is U_(H-2) inside W_z(H) (the condition for the cut [H-1, H])?
usage: python3 stage12_check.py plays.json index stage(1-based)"""
import sys, json
import numpy as np
from engine import State, wmat, rank_mod
Z = json.load(open(sys.argv[1])); k, q = Z['k'], Z['q']; play = Z['plays'][int(sys.argv[2])]; st = int(sys.argv[3])
S = State(k, q)
for x, H, nu in play[:st - 1]:
    S.apply(x, H, np.array(nu, np.int64))
z, H, nu = play[st - 1]
W = wmat(S.Ub, S.u, H, z, k, q, S.invs)
rW = rank_mod(W.copy(), q)
rWU = rank_mod(np.vstack([W, S.basis(H - 2)]), q)
D = S.D()
print('stage', st, 'node', z, 'order', H, 'u', S.u.tolist(), 'rank W_z(H)', rW, 'slack', S.u[H] - rW, 'generic slack', S.u[H] - D[H, 1:].max(),
      ' U_(H-2) inside W_z(H):', rWU == rW, ' number of x in F_q^* with slack >= 1 at level H:', int(sum(S.u[H] > D[H, x] for x in range(1, q))))
