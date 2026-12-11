"""Over F_q: how often does stage 11 (node x) admit a stage 12 at a special node z with cut exactly [6,7]?
Stages 1-9 random generic in the d_7 = 10 pattern; stage 10 at a special node y (level 6) if one exists in F_q.
usage: python3 explore_fq.py q nstates seed"""
import sys
import numpy as np
from engine import State, wmat, rank_mod

q, nst, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
rng = np.random.default_rng(seed)
k = 7
pat = [(7, 0), (1, 1), (2, 2), (3, 2), (3, 3), (4, 3), (4, 4), (5, 4), (5, 4), (6, 5)]


def move(S, H, L, x):
    A = S.annihilator(H, x, L)
    if A.shape[0] == 0:
        return None
    UL = S.basis(L)
    for _ in range(20):
        nu = (rng.integers(0, q, size=A.shape[0]) @ A) % q
        if np.any((UL @ nu) % q):
            T = S.copy()
            if T.apply(x, H, nu) == L:
                return T
    return None


def opening():
    S = State(k, q)
    nu = np.zeros(k + 1, np.int64); nu[0] = 1
    S.apply(0, k, nu)
    for n, (H, L) in enumerate(pat[1:], start=2):
        D = S.D()
        unused = [x for x in range(1, q) if x not in S.used]
        if n == 10:
            cand = [x for x in unused if D[H, x] < D[H, 1:].max() and S.u[H] > D[H, x]]
        else:
            cand = [x for x in unused if D[H, x] == D[H, 1:].max() and S.u[H] > D[H, x]]
        if not cand:
            return None, n
        x = int(rng.choice(cand))
        S = move(S, H, L, x)
        if S is None:
            return None, n
    return S, 0


stats = []
for st in range(nst):
    S, fail = opening()
    if S is None:
        print('opening failed at stage', fail, flush=True); continue
    good = []
    nspec = []
    for x in range(1, q):
        if x in S.used:
            continue
        T = move(S, 6, 5, x)
        if T is None:
            continue
        D = T.D()
        gen = D[7, 1:].max()
        specs = [z for z in range(1, q) if D[7, z] < gen]
        nspec.append(len(specs))
        f = T.basis(5)
        for z in specs:
            if z in T.used:
                continue
            W = wmat(T.Ub, T.u, 7, z, k, q, T.invs)
            if rank_mod(np.vstack([W, f]), q) == rank_mod(W.copy(), q):
                good.append((x, z))
    print('state %d: used %s; #special z per x: %s; good (x,z): %s' % (st, S.used, np.bincount(nspec).tolist(), good), flush=True)
