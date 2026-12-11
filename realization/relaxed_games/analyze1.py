"""First look at sampled transitions: how far dim W_x(H) falls below the bound 2u_{H-1} - u_{H-2} of (F2).

usage: python3 analyze1.py file.npz [file.npz ...]
Prints, over all states and levels H (with U_{H-1} != 0), the distribution of
  eg = min(u_H, 2u_{H-1}-u_{H-2}) - Dmax_H    (generic defect; 0 means "generic as expected")
  es = Dmax_H - Dmin_H                        (extra drop at the best special node, all x != 0)
and at the moves made: the defect of the node used, e = 2u_{H'-1}-u_{H'-2} - dim W_x(H') at the level H' = L .. H.
"""
import sys
import numpy as np
from collections import Counter


NAMES = ['u', 'Dmax', 'Dmin', 'Dminu', 'nsp', 'v', 'vv']


def split(R, k):
    m = k + 1
    nt = 5 + 2 * m if (R.shape[1] - 5 - 2 * m) % (2 * m) == 0 and (R.shape[1] - 5 - 2 * m) // (2 * m) == 7 else 5
    nb = (R.shape[1] - nt) // (2 * m)
    b = R[:, :nb * m]; tail = R[:, nb * m:nb * m + nt]; a = R[:, nb * m + nt:]
    f = lambda X: {NAMES[i]: X[:, i * m:(i + 1) * m] for i in range(nb)}
    return f(b), tail, f(a)


if __name__ == '__main__':
    for fn in sys.argv[1:]:
        Z = np.load(fn)
        k = int(Z['k']); R = Z['R']
        B, T, A = split(R, k)
        u = B['u']
        eg, es = Counter(), Counter()
        for H in range(1, k + 1):
            um1 = u[:, H - 1]; um2 = u[:, H - 2] if H >= 2 else 0 * um1
            ok = um1 > 0
            bound = np.minimum(u[:, H], 2 * um1 - um2)
            for v in (bound - B['Dmax'][:, H])[ok]:
                eg[int(v)] += 1
            for v in (B['Dmax'][:, H] - B['Dmin'][:, H])[ok]:
                es[int(v)] += 1
        print(fn, 'k', k, 'transitions', len(R))
        print('  generic defect eg:', sorted(eg.items()))
        print('  special extra drop es:', sorted(es.items()))
        H, L, s, spec = T[:, 0], T[:, 1], T[:, 2], T[:, 3]
        print('  moves: orders H', sorted(Counter(H.tolist()).items()), ' special node used', int(spec.sum()))
        print('  slack s at the node used (u_H - dim W_x(H)):', sorted(Counter(s.tolist()).items()))
        um1 = u[np.arange(len(R)), H - 1]; um2 = np.where(H >= 2, u[np.arange(len(R)), np.maximum(H - 2, 0)], 0)
        uH = u[np.arange(len(R)), H]
        e = 2 * um1 - um2 - (uH - s)
        print('  defect at the move, 2u_{H-1}-u_{H-2}-dim W_x(H):', sorted(Counter(e.tolist()).items()))
        print('  same, special nodes only:', sorted(Counter(e[spec == 1].tolist()).items()))
        print('  d-sequences: best', Z['d'][Z['d'][:, -1].argmin()].tolist(), ' distribution of d_k', sorted(Counter(Z['d'][:, -1].tolist()).items()))
