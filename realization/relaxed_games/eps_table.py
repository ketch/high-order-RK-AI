"""Change of the defects eps_j = v_j - u_(j-1) in a move [L, H] (NOTES.md (F7)), by the position of j.

usage: python3 eps_table.py file.npz [...]
For each position class of j (j = L < H, L < j < H, j = H with L < H, j = H = L, j = H+1, other) prints a table
  eps_j before -> Counter of eps_j after,
and for j = H the same split by whether the node is special at H.
"""
import sys
import numpy as np
from collections import Counter, defaultdict
from analyze1 import split

tabs = defaultdict(Counter)
for fn in sys.argv[1:]:
    Z = np.load(fn); k = int(Z['k'])
    B, T, A = split(Z['R'], k)
    m = k + 1
    H, L = T[:, 0], T[:, 1]
    spH = T[np.arange(len(T)), 5 + m + H]
    for j in range(1, k + 1):
        e0 = B['v'][:, j] - B['u'][:, j - 1]
        e1 = A['v'][:, j] - A['u'][:, j - 1]
        assert (e0 >= 0).all() and (e1 >= 0).all()
        for i in range(len(T)):
            l, h = L[i], H[i]
            if j == l and l < h:
                c = 'j = L < H'
            elif l < j < h:
                c = 'L < j < H'
            elif j == h and l < h:
                c = 'j = H > L, special=%d' % spH[i]
            elif j == h:
                c = 'j = H = L, special=%d' % spH[i]
            elif j == h + 1:
                c = 'j = H+1'
            else:
                continue
            tabs[c][(int(e0[i]), int(e1[i]))] += 1
for c in sorted(tabs):
    print(c)
    by = defaultdict(Counter)
    for (a, b), n in tabs[c].items():
        by[a][b] += n
    for a in sorted(by):
        print('   eps before %d -> after %s' % (a, dict(sorted(by[a].items()))))
