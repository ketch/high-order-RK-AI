"""Targeted test of H1 (../growth14/NOTES.md) in the distinct-node game over F_q.

For each trial: play a random prefix of r stages (r random), choose j (0 <= j <= k-2), record x = u_j, kappa = u_(j+1) - u_j - 1,
then continue with random legal moves of order H >= j+2 only (random node among unused ones, preferring special nodes with
probability 1/2; random functional; no extension limit).  If U_k = 0 is reached, F_(j+2) was exhausted at the switch, and
H1 predicts x <= 2 kappa.  Prints the largest x reached for each kappa and any violation.
usage: python3 h1_target.py k q trials seed
"""
import sys
import numpy as np
from collections import defaultdict
from engine import State

k, q, trials, seed = map(int, sys.argv[1:5])
rng = np.random.default_rng(seed)


def legal(S, Hmin):
    D = S.D()
    return [(x, H) for H in range(Hmin, k + 1) for x in range(1, q) if x not in S.used and S.u[H] > D[H, x]]


def move(S, x, H):
    A = S.annihilator(H, x, 0)
    UH = S.basis(H)
    for _ in range(30):
        nu = (rng.integers(0, q, size=A.shape[0]) @ A) % q
        if np.any((UH @ nu) % q):
            T = S.copy(); T.apply(x, H, nu); return T
    return None


best = defaultdict(int); viol = []; fin = 0
for t in range(trials):
    S = State(k, q)
    nu = np.zeros(k + 1, np.int64); nu[0] = 1; S.apply(0, k, nu)
    r = int(rng.integers(0, 3 * k))
    for _ in range(r):
        P = legal(S, 1)
        if not P or S.u[k] == 0:
            break
        x, H = P[rng.integers(len(P))]
        T = move(S, x, H)
        if T is not None:
            S = T
    if S.u[k] == 0:
        continue
    j = int(rng.integers(0, k - 1))
    xx, kap = int(S.u[j]), int(S.u[j + 1] - S.u[j] - 1)
    while S.u[k] > 0:
        P = legal(S, j + 2)
        if not P:
            break
        D = S.D()
        sp = [(x, H) for x, H in P if D[H, x] < D[H, 1:].max()]
        pool = sp if sp and rng.random() < 0.5 else P
        x, H = pool[rng.integers(len(pool))]
        T = move(S, x, H)
        if T is not None:
            S = T
    if S.u[k] == 0:
        fin += 1
        best[kap] = max(best[kap], xx)
        if xx > 2 * kap:
            viol.append((t, j, xx, kap))
print('k', k, 'q', q, 'trials', trials, 'finished with orders >= j+2 after the switch:', fin)
print('largest x by kappa:', dict(sorted(best.items())))
print('violations of x <= 2 kappa:', len(viol), viol[:10])
