"""Over F_q: replay a saved play up to stage 10, then scan all nodes x of stage 11 (cut [5,6]) and report the
special nodes z at level 7 and whether U_5 lies in W_z(7).  usage: python3 play_x_scan.py plays.json index"""
import sys, json
import numpy as np
from engine import State, wmat, rank_mod
Z = json.load(open(sys.argv[1])); k, q = Z['k'], Z['q']; play = Z['plays'][int(sys.argv[2])]
S = State(k, q)
for x, H, nu in play[:10]:
    S.apply(x, H, np.array(nu, np.int64))
print('used', S.used, 'u', S.u.tolist(), 'play x11 =', play[10][0], 'z12 =', play[11][0])
for x in range(1, q):
    if x in S.used:
        continue
    A = S.annihilator(6, x, 5)
    T = None
    for a in A:
        if np.any((S.basis(5) @ a) % q):
            T = S.copy(); L = T.apply(x, 6, a); assert L == 5; break
    if T is None:
        print('x', x, 'no move'); continue
    D = T.D(); gen = D[7, 1:].max()
    specs = [z for z in range(1, q) if D[7, z] < gen]
    res = []
    for z in specs:
        W = wmat(T.Ub, T.u, 7, z, k, q, T.invs)
        res.append((z, bool(rank_mod(np.vstack([W, T.basis(5)]), q) == rank_mod(W.copy(), q))))
    print('x', x, 'special z', res)
