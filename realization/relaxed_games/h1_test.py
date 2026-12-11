"""Test of hypothesis H1 of ../growth14/NOTES.md in the distinct-node game, on saved plays.

H1: if F_(j+2) is exhausted at s (every stage after s has order >= j+2), then x(s) <= 2 kappa(s), where
x = u_j(s) = dim U_j(s), b = u_(j+1)(s) - u_j(s), kappa = b - 1.
In the game: for every play, every prefix s (after stage s) and every j with j+2 <= k such that all later stages have
order >= j+2, check u_j <= 2(u_(j+1) - u_j - 1).  (Orders equal to k mean ">= k", so j+2 <= k is required.)
Also records the largest x seen for each kappa, and whether the weaker form of [G10] Lemma 5 (kappa = 1: x <= 2) holds.
usage: python3 h1_test.py plays.json [...]
"""
import sys
import json
import numpy as np
from collections import defaultdict
from engine import State

worst = defaultdict(int)
viol = []
nchk = 0
for fn in sys.argv[1:]:
    Z = json.load(open(fn)); k, q = Z['k'], Z['q']
    for pi, play in enumerate(Z['plays']):
        S = State(k, q)
        us = []
        for x, H, nu in play:
            S.apply(x, H, np.array(nu, np.int64))
            us.append(S.u.copy())
        orders = [H for x, H, nu in play]
        for s in range(len(play)):
            later = orders[s + 1:]
            for j in range(0, k - 1):
                if all(o >= j + 2 for o in later):
                    u = us[s]
                    xx, b = int(u[j]), int(u[j + 1] - u[j])
                    if b < 1:
                        continue          # U_(j+1) = U_j: kappa < 0 does not occur in the tableau setting (b >= 1 there)
                    nchk += 1
                    kap = b - 1
                    worst[kap] = max(worst[kap], xx)
                    if xx > 2 * kap:
                        viol.append((fn, pi, s + 1, j, xx, kap))
print('checks', nchk, ' largest x by kappa:', dict(sorted(worst.items())))
print('violations of x <= 2 kappa:', len(viol))
for v in viol[:20]:
    print('  file %s play %d after stage %d, j = %d: x = %d, kappa = %d' % v)
