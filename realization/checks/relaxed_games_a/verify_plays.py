"""Checker A: independent replay of the stored plays of realization/relaxed_games (json files with k, q, d_k, plays).

usage: python3 verify_plays.py file.json [index ...]
Every move is checked from the definitions (game.py): node in F_q, distinct, nu supported on P_H, nu kills W_x(H),
nu does not kill U_H, the levels that drop form [L, H]; closure U_(j-1) + tU_(j-1) + JU_(j-1) in U_j after each move;
U_k = 0 at the end; the d-sequence from the orders. Prints per stage: node, [L, H], slack at H, special at H (dim W_x(H)
below its maximum over F_q^*), u and v = dim Delta(U_j) after the stage.
"""
import sys
import json
from game import Game

fn = sys.argv[1]
Z = json.load(open(fn))
k, q = Z['k'], Z['q']
idxs = [int(a) for a in sys.argv[2:]] or list(range(len(Z['plays'])))
for idx in idxs:
    play = Z['plays'][idx]
    G = Game(k, q)
    print('== %s play %d: k %d q %d, %d stages' % (fn, idx, k, q, len(play)))
    us = []
    for n, (x, H, nu) in enumerate(play):
        uH = len(G.U[H])
        dimx = G.dimW(H, x)
        gen = max(G.dimW(H, y) for y in range(1, q)) if H >= 1 else 0
        L = G.apply(x, H, nu)
        u = G.u()
        v = [len(G.delta(j)) for j in range(k + 1)]
        us.append(u)
        print('stage %2d node %2d cut [%d,%d] slack_H %d generic_slack_H %d special_H %s u %s v %s' % (
            n + 1, x, L, H, uH - dimx, uH - gen, (x != 0 and dimx < gen), u, v))
    assert all(len(B) == 0 for B in G.U), "U_k != 0 at the end"
    d = G.d()
    print('d =', d, ' claimed d_k =', Z['d_k'], ' OK' if d[k] == Z['d_k'] else ' MISMATCH')
    assert d[k] == Z['d_k']
    # H1' instances: after each stage s, the largest j with U_j != 0 such that all later stages have order >= j+2
    orders = G.orders
    print('cuts', G.cuts)
    for s in range(len(play)):
        for j in range(k - 1):
            if us[s][j] and all(H >= j + 2 for H in orders[s + 1:]):
                print("H1' instance: after stage %d, j %d, x = u_j = %d, kappa = u_(j+1) - u_j - 1 = %d (later orders %s)" % (
                    s + 1, j, us[s][j], us[s][j + 1] - us[s][j] - 1, sorted(set(orders[s + 1:]))))
