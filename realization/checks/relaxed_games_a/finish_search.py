"""Checker A: over F_q, after stage 11 of a stored d_7 = 10 play, which stage-12 moves of order 7 can be completed with
stages of order 7 only (so that d_7 = 10)?  Tests NOTES2 A1 step 3 ("the resulting state (u = (0,...,0,3,6)) ... cannot be
finished with stages of order 7"), which exact.py tested only with random (generic) nodes.

For every unused nonzero node z with slack >= 1 at level 7 and every hyperplane (all functionals up to scale), apply stage 12;
then an exhaustive depth-first search over stages of order 7 (distinct unused nonzero nodes, all hyperplanes) decides whether
U_6 can be made 0 (after which U_7 is finished by stages of order 7, since then W_x(7) = 0).
usage: python3 finish_search.py plays.json index [cap]
"""
import sys
import json
from game import Game
from d4_search_lib import hyperplanes

fn, idx = sys.argv[1], int(sys.argv[2])
cap = int(sys.argv[3]) if len(sys.argv) > 3 else 200000
Z = json.load(open(fn))
k, q = Z['k'], Z['q']
assert k == 7
play = Z['plays'][idx]
G = Game(k, q)
for x, H, nu in play[:11]:
    G.apply(x, H, nu)
print('after stage 11: u', G.u(), flush=True)


def key(G):
    return tuple(tuple(map(tuple, B)) for B in G.U[:7])


def finishable(G0):
    seen = set()
    stack = [G0]
    while stack:
        g = stack.pop()
        if not g.U[6]:
            return True, len(seen)
        kk = (key(g), tuple(sorted(g.nodes)))
        if kk in seen:
            continue
        seen.add(kk)
        if len(seen) > cap:
            return None, len(seen)
        for x in range(1, q):
            if x in g.nodes:
                continue
            if g.dimW(7, x) >= len(g.U[7]):
                continue
            for nu in hyperplanes(g, 7, x, q, k):
                if not any(sum(a * b for a, b in zip(r, nu)) % q for r in g.U[6]):
                    continue             # must cut level 6 to make progress on U_6 (stages cutting only level 7 do not help)
                g2 = g.copy()
                g2.apply(x, 7, nu, check=False)
                stack.append(g2)
    return False, len(seen)


for z in range(1, q):
    if z in G.nodes or G.dimW(7, z) >= len(G.U[7]):
        continue
    for nu in hyperplanes(G, 7, z, q, k):
        G2 = G.copy()
        L = G2.apply(z, 7, nu)
        res, n = finishable(G2)
        print('stage 12 at z = %d: cut [%d,7], u %s, generic slack at 7 = %d, finishable with order-7 stages: %s (%d states)' % (
            z, L, G2.u(), len(G2.U[7]) - max(G2.dimW(7, y) for y in range(1, q)), res, n), flush=True)
