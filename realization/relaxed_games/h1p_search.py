"""Adversarial test of H1' (NOTES2.md, Section B): exhaustive search over F_q in the U-game with FREE node reuse.

H1': if every stage after s has order >= j+2, then U_j(s) = 0.
The U-game with free node reuse (any x in F_q, also 0 and earlier nodes; the only condition is that the hyperplane contains
W_x(H)) contains every transition of the distinct-node game and every transition of the real game with repeated nodes (for a
repeated node y the real condition is nu ⊥ J U_(H-1) + (t-y) U^(y)_(H-1) with U^(y) ⊇ U_(H-1), which is stronger). So a state
reachable in the real game is reachable here, and a continuation of the real game is one here: if H1' holds in this relaxed game
for all reachable states, it holds for the distinct-node game and the row model with repeated nodes (over F_q).
A move = (x, H, hyperplane K of U_H containing W_x(H)); U_i <- U_i cap K for i <= H (U_i is inside U_H). The search enumerates
all hyperplanes (all projective points of (U_H / W_x(H))^*) and all x in F_q.
For each prefix state (random plays of the relaxed game, `nprefix` of them, every prefix of each) and each j with U_j != 0, a
breadth-first search over the moves of order >= j+2 (states identified by the flag) looks for a state with U_j = 0
(a counterexample, reported with its moves) up to `cap` states; 'exhausted' means the whole reachable set was searched.
Node 0 is excluded after the first stage (option zero=1 allows it): reusing node 0 under the W-condition alone gives spurious
moves (for example t in U_1 cut by a stage of order 3 at node 0 right after the first stage), while in the real game a stage
with node 0 needs rows vanishing at all earlier node-0 stages, which this model does not track.
usage: python3 h1p_search.py k q nprefix cap seed [zero]
"""
import sys
import itertools
import numpy as np
from engine import State, wmat, rref_mod, cut_level, nullspace_mod

k, q, nprefix, cap, seed = map(int, sys.argv[1:6])
ZERO = int(sys.argv[6]) if len(sys.argv) > 6 else 0
rng = np.random.default_rng(seed)
invs = np.array([0] + [pow(i, q - 2, q) for i in range(1, k + 2)], dtype=np.int64)


def key(Ub, u):
    return tuple(tuple(map(tuple, Ub[j, :u[j], :])) for j in range(k + 1))


def moves(Ub, u, Hmin):
    """all (x, H, newUb, newu) with H >= Hmin, x in F_q, hyperplanes of U_H containing W_x(H)."""
    for H in range(Hmin, k + 1):
        if u[H] == 0:
            continue
        B = Ub[H, :u[H], :]
        piv = [int(np.nonzero(r)[0][0]) for r in B]
        for x in range(0 if ZERO else 1, q):
            if H >= 1 and u[H - 1] > 0:
                W = wmat(Ub, u, H, x, k, q, invs)
                # coordinates of W in the RREF basis B: entries at the pivot columns
                C = W[:, piv] % q
                N = nullspace_mod(C.astype(np.int64), u[H], q)       # functionals phi on U_H (coords) killing W
            else:
                N = np.eye(u[H], dtype=np.int64)
            s = N.shape[0]
            if s == 0:
                continue
            for lead in range(s):
                for rest in itertools.product(range(q), repeat=s - lead - 1):
                    coef = np.array([0] * lead + [1] + list(rest), np.int64)
                    phi = (coef @ N) % q
                    nu = np.zeros(k + 1, np.int64)
                    nu[piv] = phi
                    nUb = Ub.copy(); nu_ = u.copy()
                    for i in range(H + 1):
                        nb, n = cut_level(Ub[i], int(u[i]), nu, q)
                        nUb[i], nu_[i] = nb, n
                    yield x, H, nUb, nu_


def initial():
    S = State(k, q)
    nu = np.zeros(k + 1, np.int64); nu[0] = 1
    S.apply(0, k, nu)
    return S.Ub.copy(), S.u.copy()


stats = {'searches': 0, 'exhausted': 0, 'capped': 0, 'counterexamples': 0}
from collections import Counter
tested, killed = Counter(), Counter()
seen_pairs = set()
for pr in range(nprefix):
    Ub, u = initial()
    path = []
    while u[k] > 0:
        # test every j at this prefix state
        for j in range(0, k - 1):
            if u[j] == 0 or u[j + 1] - u[j] < 1:
                continue
            kk = (key(Ub, u), j)
            if kk in seen_pairs:
                continue
            seen_pairs.add(kk)
            stats['searches'] += 1
            xk = (int(u[j]), int(u[j + 1] - u[j] - 1))
            frontier = [(Ub, u, [])]
            visited = {key(Ub, u)}
            found = None
            while frontier and found is None and len(visited) < cap:
                nxt = []
                for (B0, u0, mv) in frontier:
                    for x, H, B1, u1 in moves(B0, u0, j + 2):
                        kk1 = key(B1, u1)
                        if kk1 in visited:
                            continue
                        visited.add(kk1)
                        if u1[j] == 0:
                            found = mv + [(x, H)]
                            break
                        nxt.append((B1, u1, mv + [(x, H)]))
                    if found is not None:
                        break
                frontier = nxt
            if found is not None or not frontier:
                tested[xk] += 1
            if found is not None:
                killed[xk] += 1
                stats['counterexamples'] += 1
                print('COUNTEREXAMPLE candidate: prefix', path, 'j', j, 'u', u.tolist(), 'continuation (x, H):', found, flush=True)
            elif not frontier:
                stats['exhausted'] += 1
            else:
                stats['capped'] += 1
        # random move of the relaxed game (any order)
        allm = list(moves(Ub, u, 1))
        if not allm:
            break
        x, H, Ub, u = allm[rng.integers(len(allm))]
        path.append((int(x), int(H)))
    print('prefix', pr, 'stages', len(path), stats, flush=True)
print('k', k, 'q', q, 'final', stats)
print('(x, kappa) of the completed searches:', dict(sorted(tested.items())))
print('(x, kappa) where U_j could be killed by stages of order >= j+2:', dict(sorted(killed.items())))
