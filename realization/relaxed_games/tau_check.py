"""Is the generic dimension of T_x(U_(H-1)) equal to v_(H-1) = dim Delta(U_(H-1))?  And how large is the special excess?

usage: python3 tau_check.py file.npz [...]   (files written by sample.py with nb = 7)
tau_gen = 2u_(H-1) - Dmax_H (generic dim T_x), tau_max = 2u_(H-1) - Dmin_H (largest over x in F_q^*).
Prints the distribution of tau_gen - v_(H-1) and of tau_max - tau_gen (levels with U_(H-1) != 0), and of the slack at the node
used minus the 'Delta-generic' slack u_H - 2u_(H-1) + v_(H-1).
"""
import sys
import numpy as np
from collections import Counter
from analyze1 import split

for fn in sys.argv[1:]:
    Z = np.load(fn); k = int(Z['k'])
    B, T, A = split(Z['R'], k)
    c1, c2 = Counter(), Counter()
    for X in (B, A):
        u, v = X['u'], X['v']
        for H in range(1, k + 1):
            ok = u[:, H - 1] > 0
            tg = 2 * u[:, H - 1] - X['Dmax'][:, H]; tm = 2 * u[:, H - 1] - X['Dmin'][:, H]
            cap = X['Dmax'][:, H] == u[:, H]     # capped: W_x(H) = U_H generically, tau_gen not determined by the cap
            for a, b, cp in zip((tg - v[:, H - 1])[ok], (tm - tg)[ok], cap[ok]):
                c1[(int(a), bool(cp))] += 1; c2[int(b)] += 1
    H, s = T[:, 0], T[:, 2]
    i = np.arange(len(H))
    u, v = B['u'], B['v']
    sg = u[i, H] - 2 * u[i, H - 1] + v[i, H - 1]
    print(fn, 'k', k)
    print('  (tau_gen - v_(H-1), capped):', sorted(c1.items()))
    print('  tau_max - tau_gen:', sorted(c2.items()))
    print('  slack at the move minus Delta-generic slack:', sorted(Counter((s - np.maximum(sg, 0)).tolist()).items()))
