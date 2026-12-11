"""Checker A: over F_q, can a d_7 = 10 play continue after a stage 12 that cuts [5, 7] instead of [6, 7]?
(NOTES2 A1 step 3 says, labelled [X], that the state after such a stage "cannot be finished with stages of order 7";
exact.py only tried random nodes, never special ones.)

Random prefixes following the pattern of stages 1-11 of the d_7 = 10 play (orders and lowest levels cut; stage 10 at a special
node, the others at non-special nodes), then every stage-12 move of order 7 (all unused nodes with slack >= 1 at level 7, all
hyperplanes), then an exhaustive search over stages of order 7 (finish_search.finishable) for each resulting state.
usage: python3 branch57.py q tries seed
"""
import sys
import random
from gf import nullspace, dot
from game import Game
from d4_search_lib import hyperplanes

q, tries, seed = map(int, sys.argv[1:4])
k = 7
rng = random.Random(seed)
pattern = [(1, 1, False), (2, 2, False), (3, 2, False), (3, 3, False), (4, 3, False), (4, 4, False), (5, 4, False),
           (5, 4, False), (6, 5, True), (6, 5, False)]
cap = 100000


def key(G):
    return tuple(tuple(map(tuple, B)) for B in G.U[:7])


def finishable(G0):
    seen = set()
    stack = [G0]
    while stack:
        g = stack.pop()
        if not g.U[6]:
            return True
        kk = (key(g), tuple(sorted(g.nodes)))
        if kk in seen:
            continue
        seen.add(kk)
        if len(seen) > cap:
            return None
        for x in range(1, q):
            if x in g.nodes or g.dimW(7, x) >= len(g.U[7]):
                continue
            for nu in hyperplanes(g, 7, x, q, k):
                if not any(dot(r, nu, q) for r in g.U[6]):
                    continue
                g2 = g.copy()
                g2.apply(x, 7, nu, check=False)
                stack.append(g2)
    return False


def pattern_move(G, H, L, sp):
    unused = [x for x in range(1, q) if x not in G.nodes]
    dims = {x: G.dimW(H, x) for x in unused}
    gen = max(dims.values())
    cand = [x for x in unused if (dims[x] < gen) == sp and dims[x] < len(G.U[H])]
    rng.shuffle(cand)
    for x in cand[:6]:
        rows = [w[:H + 1] for w in G.W(H, x)] + ([b[:H + 1] for b in G.U[L - 1]] if L >= 1 else [])
        N = [v + [0] * (k - H) for v in nullspace(rows, H + 1, q)]
        if not N:
            continue
        for _ in range(20):
            nu = [0] * (k + 1)
            for v in N:
                c = rng.randrange(q)
                nu = [(a + c * b) % q for a, b in zip(nu, v)]
            if any(dot(b, nu, q) for b in G.U[L]):
                G2 = G.copy()
                assert G2.apply(x, H, nu, check=False) == L
                return G2
    return None


stats = {}
for t in range(tries):
    G = Game(k, q)
    G.apply(0, k, [1] + [0] * k)
    for (H, L, sp) in pattern:
        G = pattern_move(G, H, L, sp)
        if G is None:
            break
    if G is None:
        stats['prefix failed'] = stats.get('prefix failed', 0) + 1
        continue
    G.check_closure()
    stats['prefixes'] = stats.get('prefixes', 0) + 1
    for z in range(1, q):
        if z in G.nodes or G.dimW(7, z) >= len(G.U[7]):
            continue
        for nu in hyperplanes(G, 7, z, q, k):
            G2 = G.copy()
            L = G2.apply(z, 7, nu, check=False)
            res = finishable(G2)
            kk = 'stage 12 cuts [%d,7], u %s: finishable %s' % (L, G2.u(), res)
            stats[kk] = stats.get(kk, 0) + 1
            if L == 5 and res:
                print('try', t, ': [5,7] branch finishable; nodes', G2.nodes, flush=True)
    if t % 20 == 19:
        print(t + 1, stats, flush=True)
print('final', stats)
