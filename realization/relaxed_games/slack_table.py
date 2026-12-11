"""Largest observed slack u_j - dim W_x(j) as a function of the local dimension pattern (u_{j-2}, u_{j-1}, u_j).

usage: python3 slack_table.py out.txt file.npz [file.npz ...]
For every sampled state (before and after each transition) and level j = 1..k with u_j > 0:
  a  = u_j - Dmax_j   (generic slack),  sp = u_j - Dmin_j (best slack over all x in F_q^*),
  a0 = max(0, u_j - 2u_{j-1} + u_{j-2}) if u_{j-1} > 0, else u_j  (the value if W_x(j) had its largest possible dimension, (F2)).
Writes the table pattern -> (count, max a, max sp, a0) and prints the patterns where max sp > a0.
"""
import sys
import numpy as np
from analyze1 import split

out = sys.argv[1]
tab = {}
for fn in sys.argv[2:]:
    Z = np.load(fn); k = int(Z['k'])
    B, T, A = split(Z['R'], k)
    for X in (B, A):
        u, Dmax, Dmin = X['u'], X['Dmax'], X['Dmin']
        for j in range(1, k + 1):
            um2 = u[:, j - 2] if j >= 2 else np.zeros(len(u), np.int64)
            key = np.stack([um2, u[:, j - 1], u[:, j]], 1)
            a = u[:, j] - Dmax[:, j]; sp = u[:, j] - Dmin[:, j]
            for kk, aa, ss in zip(map(tuple, key), a, sp):
                if kk[2] == 0:
                    continue
                c, ma, ms = tab.get(kk, (0, -1, -1))
                tab[kk] = (c + 1, max(ma, int(aa)), max(ms, int(ss)))
with open(out, 'w') as f:
    for kk in sorted(tab):
        c, ma, ms = tab[kk]
        a0 = max(0, kk[2] - 2 * kk[1] + kk[0]) if kk[1] > 0 else kk[2]
        f.write('%s count %d max_a %d max_sp %d a0 %d\n' % (kk, c, ma, ms, a0))
bad = [(kk, tab[kk]) for kk in sorted(tab) if tab[kk][2] > (max(0, kk[2] - 2 * kk[1] + kk[0]) if kk[1] > 0 else kk[2])]
print('patterns', len(tab), '; patterns with max slack above a0:', len(bad))
for kk, v in bad:
    a0 = max(0, kk[2] - 2 * kk[1] + kk[0])
    print('  (u_{j-2},u_{j-1},u_j) =', kk, 'count', v[0], 'max generic slack', v[1], 'max special slack', v[2], 'a0', a0)
