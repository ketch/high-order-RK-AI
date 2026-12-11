"""Beam search in the distinct-node U-game over F_q that offers special nodes deliberately (NOTES2.md, Section A2).

usage: python3 beam2.py k q B M seed lam out.json [C mu]
Beam over the number of stages. For each state and each level H with u_H > 0, candidate nodes are all unused special nodes at H
(dim W_x(H) below its generic value; at most 6) and 2 random unused generic nodes; for each node, random lowest levels L and
random functionals nu killing W_x(H) + U_(L-1) and cutting U_L (an exact move of order H cutting [L, H]); at most M children per
state are drawn at random from these. key = d so far + lam * sum(u)/(k+1) - mu * (number of levels where only special nodes
give a legal move); at most C states per signature (u, d, that set of levels) are kept.
Writes the best play (moves: node, order, functional) to out.json in the format of sample.py's *_best.json.
"""
import sys
import json
import time
import numpy as np
from engine import State

k, q, B, M, seed, lam, out = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), float(sys.argv[6]), sys.argv[7]
rng = np.random.default_rng(seed)
C = int(sys.argv[8]) if len(sys.argv) > 8 else 3
mu = float(sys.argv[9]) if len(sys.argv) > 9 else 0.0


def sponly(S):
    D = S.D()
    unused = [x for x in range(1, q) if x not in S.used]
    return tuple(H for H in range(1, k + 1) if S.u[H] > 0 and S.u[H] <= D[H, 1:].max()
                 and any(S.u[H] > D[H, x] for x in unused))


def cost(S):
    return sum(1 for o in S.orders if o < k)


def children(S, moves):
    D = S.D()
    unused = [x for x in range(1, q) if x not in S.used]
    cands = []
    for H in range(1, k + 1):
        if S.u[H] == 0:
            continue
        sp = [x for x in unused if D[H, x] < D[H, 1:].max() and S.u[H] > D[H, x]]
        gen = [x for x in unused if D[H, x] == D[H, 1:].max() and S.u[H] > D[H, x]]
        rng.shuffle(sp); rng.shuffle(gen)
        for x in sp[:6] + gen[:2]:
            for L in range(H + 1):
                cands.append((x, H, L))
    rng.shuffle(cands)
    out = []
    for x, H, L in cands:
        if len(out) >= M:
            break
        A = S.annihilator(H, x, L)
        if A.shape[0] == 0:
            continue
        UL = S.basis(L)
        if not np.any((UL @ A.T) % q):
            continue
        for _ in range(10):
            nu = (rng.integers(0, q, size=A.shape[0]) @ A) % q
            if np.any((UL @ nu) % q):
                break
        T = S.copy()
        Lr = T.apply(x, H, nu)
        assert Lr == L
        out.append((T, moves + [(int(x), int(H), [int(c) for c in nu])]))
    return out


S0 = State(k, q)
nu0 = np.zeros(k + 1, np.int64); nu0[0] = 1
S0.apply(0, k, nu0)
beam = [(S0, [(0, k, [1] + [0] * k)])]
best = None
t0 = time.time()
depth = 0
while beam:
    depth += 1
    kids = []
    for S, mv in beam:
        kids += children(S, mv)
    done = [(T, mv) for T, mv in kids if T.u[k] == 0]
    for T, mv in done:
        if best is None or cost(T) < cost(best[0]):
            best = (T, mv)
    kids = [(T, mv) for T, mv in kids if T.u[k] > 0 and (best is None or cost(T) < cost(best[0]))]
    sig = {}
    for T, mv in kids:
        so = sponly(T)
        key = cost(T) + lam * T.u.sum() / (k + 1) - mu * len(so) + 1e-6 * rng.random()
        sg = (tuple(T.u), cost(T), so)
        sig.setdefault(sg, []).append((key, T, mv))
    pool = []
    for lst in sig.values():
        lst.sort(key=lambda z: z[0]); pool += lst[:C]
    pool.sort(key=lambda z: z[0])
    beam = [(T, mv) for _, T, mv in pool[:B]]
    print('depth', depth, 'kids', len(kids), 'best', None if best is None else cost(best[0]), 'time %.0f' % (time.time() - t0), flush=True)
T, mv = best
print('k', k, 'q', q, 'B', B, 'M', M, 'seed', seed, 'lam', lam, 'C', C, 'mu', mu, ': d =', T.d(), 'stages', len(mv), flush=True)
json.dump({'k': k, 'q': q, 'd_k': int(cost(T)), 'plays': [mv]}, open(out, 'w'))
