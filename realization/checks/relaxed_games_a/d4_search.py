"""Checker A, side question for item 5: in the distinct-node one-end game over F_q, is d_k <= T possible?
(The distinct-node bound d_4 >= 4 quoted in relaxed_games/NOTES.md comes from lem:opening of short_proofs.tex, a statement
about tableaux of order p >= 8; this tests whether it also holds in the one-end game.)

Exhaustive depth-first search over all plays at level k after the first stage (node 0, order k, nu = evaluation at 0)
with at most T stages of order < k (so d_k <= T) and any number of stages of order k, all nodes distinct and
nonzero, all hyperplanes; success = U_(k-1) = 0 (U_k can then be finished with stages of order k, since W_x(k) = 0).
(d_4 >= 4 for distinct nodes is quoted in relaxed_games/NOTES.md from lem:opening of short_proofs.tex, which is about
tableaux; d_(j+1) >= d_j + 2 from growth/PROOF.md, also about tableaux.)
Symmetry: the scaling t -> ct maps plays to plays and nodes x -> x/c, so the first nonzero node is fixed to 1.
usage: python3 d4_search.py q k T
"""
import sys
import itertools
from gf import rref, nullspace, dot
from game import Game

q, k, T = map(int, sys.argv[1:4])
seen = set()
nodes_count = [0]


def key(G):
    return tuple(tuple(map(tuple, B)) for B in G.U)


def hyperplanes(G, H, x):
    """all nu (up to scale) on P_H killing W_x(H) and not U_H, as vectors of length k+1."""
    W = G.W(H, x)
    rows = [w[:H + 1] for w in W]
    N = nullspace(rows, H + 1, q) if rows else [[1 if i == l else 0 for i in range(H + 1)] for l in range(H + 1)]
    # functionals modulo those killing U_H: enumerate the projective space of span(N) restricted to U_H
    B = [b[:H + 1] for b in G.U[H]]
    vals = [[dot(n, b, q) for b in B] for n in N]           # each n as a functional on U_H
    R = rref(vals, q)
    s = len(R)
    out = []
    for lead in range(s):
        for rest in itertools.product(range(q), repeat=s - lead - 1):
            coef = [0] * lead + [1] + list(rest)
            phi = [sum(c * r[i] for c, r in zip(coef, R)) % q for i in range(len(B))]
            # lift phi (values on the basis B of U_H) to a functional on P_H that kills W: solve in span(N)
            # find combination of N with these values: solve vals^T a = phi
            M = [[vals[a][i] for a in range(len(N))] + [phi[i]] for i in range(len(B))]
            # solve by nullspace of [vals^T | -phi]
            Maug = [[vals[a][i] for a in range(len(N))] + [(-phi[i]) % q] for i in range(len(B))]
            ns = nullspace(Maug, len(N) + 1, q)
            sol = None
            for v in ns:
                if v[-1] % q:
                    iv = pow(v[-1], q - 2, q)
                    sol = [c * iv % q for c in v[:-1]]
                    break
            assert sol is not None
            nu = [sum(sol[a] * N[a][i] for a in range(len(N))) % q for i in range(H + 1)] + [0] * (k - H)
            out.append(nu)
    return out


def dfs(G, cnt):
    nodes_count[0] += 1
    if not G.U[k - 1]:
        return G
    kk = (key(G), tuple(sorted(G.nodes)), cnt)
    if kk in seen:
        return None
    seen.add(kk)
    first = len(G.nodes) == 1
    for H in range(1, k + 1):
        if H < k and cnt >= T:
            continue
        if not G.U[H]:
            continue
        xs = [1] if first else [x for x in range(1, q) if x not in G.nodes]
        for x in xs:
            for nu in hyperplanes(G, H, x):
                G2 = G.copy()
                G2.apply(x, H, nu, check=False)
                r = dfs(G2, cnt + (1 if H < k else 0))
                if r is not None:
                    return r
    return None


G = Game(k, q)
G.apply(0, k, [1] + [0] * k)
r = dfs(G, 0)
print('k', k, 'T', T, 'q', q, 'nodes visited', nodes_count[0], 'distinct states', len(seen))
if r is None:
    print('k %d: no distinct-node play with d_k <= %d over F_%d' % (k, T, q))
else:
    r.check_closure()
    print('FOUND: nodes', r.nodes, 'orders', r.orders, 'cuts', r.cuts, 'u', r.u(), 'd so far', r.d())
