"""Moves that keep more defect than the generic rule (NOTES.md (F8)): is the 'tower slack' u_H - 2v_H + vv_H positive there?

Conjecture C3 [H]: a functional nu that kills J Delta(U_H) + (t-x) Delta(U_H) and cuts U_H exists only if
u_H - 2 v_H + vv_H >= 1 (the analog of C1 for the space Delta(U_H) in place of U_(H-1)), and keeping all of the defect at H
needs such a nu.  usage: python3 exc_check.py file.npz [...]
"""
import sys
import numpy as np
from collections import Counter
from analyze1 import split

c = Counter()
for fn in sys.argv[1:]:
    Z = np.load(fn); k = int(Z['k'])
    B, T, A = split(Z['R'], k)
    i = np.arange(len(T)); H, L = T[:, 0], T[:, 1]
    eH = B['v'][i, H] - np.where(H >= 1, B['u'][i, np.maximum(H - 1, 0)], 0)
    eH1 = A['v'][i, H] - np.where(H >= 1, A['u'][i, np.maximum(H - 1, 0)], 0)
    gen = np.maximum(0, eH - np.where(L < H, 2, 3))
    sig = B['u'][i, H] - 2 * B['v'][i, H] + B['vv'][i, H]
    for a, b, g, s, l, h in zip(eH, eH1, gen, sig, L, H):
        if h == 0:
            continue
        c[('L<H' if l < h else 'L=H', 'kept %d' % (b - g), 'tower slack %d' % s)] += 1
for key in sorted(c):
    print(key, c[key])
