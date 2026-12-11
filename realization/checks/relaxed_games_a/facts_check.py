"""Checker A: numerical test over F_q of the facts (F1)-(F8) of relaxed_games/NOTES.md Section 1 on random states of the
distinct-node game (and on the states of the stored plays). The facts are proved by hand in CHECK.md; this is a
test of the statements as written (it catches a wrong index or sign), not a proof.

usage: python3 facts_check.py k q nplays seed [plays.json ...]
For every state reached and every level H (1..k) with U_(H-1) != 0 and every x in F_q (F2, F5 also at x = 0):
  (F1) W_x(H) inside U_H;  (F2) dim W_x(H) <= 2u_(H-1) - u_(H-2);  (F3) dim W_x(H) >= u_(H-1) + 1 (x != 0);
  (F4) dim W_x(H) = 2u_(H-1) - dim T_x(U_(H-1)) and J U_(H-2) inside T_x (x != 0);
  (F5) J Delta(U_(H-1)) inside T_x, U_(H-1) inside Delta(U_H), dim W_x(H) <= 2u_(H-1) - v_(H-1);
  (F6) T_x cap T_x' = J Delta(U_(H-1)) for all pairs of distinct nonzero x, x' with an excess (dim T_x > v) and for
       random other pairs;
and for every move [L, H] with functional nu at node x:
  (F7) Delta(U_j cap ker nu) = Delta(U_j) cap ker nu for j <= H-1; v_j drops by <= 1 for j <= H-1, by exactly 1 if j-1 >= L;
       v_j unchanged for j > H; eps rules: unchanged for j < L and L < j < H, drop 0 or 1 at j = L < H, +1 at H+1,
       unchanged above H+1;
  (F8) eps_H' = dim{e in E : nu(Je) = nu((t-x)e) = 0} (L < H), = dim{e in E : nu(e) = nu(Je) = nu(te) = 0} (L = H),
       for a complement E of U_(H-1) in Delta(U_H).
"""
import sys
import json
import random
from gf import rref, rank, nullspace, dot, Jop, tmul, intersect
from game import Game

k, q, nplays, seed = map(int, sys.argv[1:5])
files = sys.argv[5:]
rng = random.Random(seed)
cnt = {}


def ok(name, cond, info=''):
    cnt[name] = cnt.get(name, 0) + 1
    assert cond, (name, info)


def check_state(G):
    u = G.u()
    for H in range(1, k + 1):
        if u[H - 1] == 0:
            continue
        U1 = G.U[H - 1]
        D1 = G.delta(H - 1)
        v1 = len(D1)
        JD = rref([Jop(g, q) for g in D1], q)
        JU2 = rref([Jop(g, q) for g in G.U[H - 2]], q) if H >= 2 else []
        u2 = u[H - 2] if H >= 2 else 0
        # U_(H-1) inside Delta(U_H)
        DH = G.delta(H)
        ok('F5 U_(H-1) in Delta(U_H)', rank(DH + U1, q) == len(DH))
        Ts = {}
        for x in range(q):
            W = G.W(H, x)
            dW = len(W)
            ok('F1 W in U_H', rank(G.U[H] + W, q) == u[H])
            ok('F2', dW <= 2 * u[H - 1] - u2, (H, x, dW, u))
            ok('F5 bound', dW <= 2 * u[H - 1] - v1, (H, x, dW, u, v1))
            if x == 0:
                continue
            ok('F3', dW >= u[H - 1] + 1, (H, x))
            T = G.T(H - 1, x)
            Ts[x] = T
            ok('F4 dim', dW == 2 * u[H - 1] - len(T), (H, x, dW, len(T)))
            ok('F4 JU_(H-2) in T', rank(T + JU2, q) == len(T))
            ok('F5 JDelta in T', rank(T + JD, q) == len(T))
        exc = [x for x in Ts if len(Ts[x]) > v1]
        pairs = [(a, b) for a in exc for b in range(1, q) if b != a]
        xs = list(range(1, q))
        for _ in range(10):
            a, b = rng.sample(xs, 2)
            pairs.append((a, b))
        for a, b in pairs:
            I = intersect(Ts[a], Ts[b], k + 1, q)
            ok('F6', len(I) == v1 and rank(I + JD, q) == v1, (H, a, b, len(I), v1))


def check_move(G, x, H, nu):
    u0 = G.u()
    v0 = [len(G.delta(j)) for j in range(k + 1)]
    D0 = [G.delta(j) for j in range(k + 1)]
    G2 = G.copy()
    L = G2.apply(x, H, nu)
    u1 = G2.u()
    v1 = [len(G2.delta(j)) for j in range(k + 1)]
    eps0 = [None] + [v0[j] - u0[j - 1] for j in range(1, k + 1)]
    eps1 = [None] + [v1[j] - u1[j - 1] for j in range(1, k + 1)]
    for j in range(1, k + 1):
        ok('eps >= 0', eps1[j] >= 0)
        if j <= H - 1:
            Dn = G2.delta(j)
            Dk = rref([g for g in D0[j]], q)
            # Delta(U_j) cap ker nu
            if Dk:
                vals = [dot(g, nu, q) for g in Dk]
                N = nullspace([vals], len(Dk), q)
                Dk = rref([[sum(c[i] * Dk[i][m] for i in range(len(Dk))) % q for m in range(k + 1)] for c in N], q)
            ok('F7 Delta commutes with cut', rref(Dn, q) == Dk, (j, H, L))
            drop = v0[j] - v1[j]
            ok('F7 drop <= 1', drop in (0, 1))
            if j - 1 >= L:
                ok('F7 drop exactly 1', drop == 1)
        if j > H:
            ok('F7 v unchanged above H', v1[j] == v0[j])
        de = eps1[j] - eps0[j]
        if j < L:
            ok('F7 eps unchanged below L', de == 0)
        elif L < j < H:
            ok('F7 eps unchanged inside', de == 0, (j, L, H))
        elif j == L and L < H:
            ok('F7 eps_L drop 0/1', de in (0, -1), (j, L, H, de))
        elif j == H + 1:
            ok('F7 eps_(H+1) +1', de == 1)
        elif j > H + 1:
            ok('F7 eps unchanged above', de == 0)
        if j == H and L < H:
            ok('F7 eps_H change = 1 - drop v_H', de == 1 - (v0[H] - v1[H]))
    if H >= 1:
        # (F8): complement E of U_(H-1) in Delta(U_H)
        DH = D0[H]
        U1 = G.U[H - 1]
        E = []
        cur = list(U1)
        for g in DH:
            if rank(cur + [g], q) > len(rref(cur, q)):
                E.append(g)
                cur.append(g)
        ok('F8 dim E = eps_H', len(E) == eps0[H])
        if E:
            if L < H:
                rows = [[dot(Jop(e, q), nu, q) for e in E], [dot(tmul(e, q, x), nu, q) for e in E]]
            else:
                rows = [[dot(e, nu, q) for e in E], [dot(Jop(e, q), nu, q) for e in E], [dot(tmul(e, q, 0), nu, q) for e in E]]
            pred = len(nullspace(rows, len(E), q))
        else:
            pred = 0
        ok('F8 eps_H formula', eps1[H] == pred, (L, H, eps0[H], eps1[H], pred))
        ok('F8 lower bound', eps1[H] >= eps0[H] - (2 if L < H else 3))
    return G2


nst = 0
for p in range(nplays):
    G = Game(k, q)
    check_state(G)
    G = check_move(G, 0, k, [1] + [0] * k)      # stage 1: node 0, order k, nu = evaluation at 0 (as in the stored plays)
    while any(G.U[k]):
        check_state(G)
        nst += 1
        mv = G.random_move(rng, prefer_special=0.5)
        if mv is None:
            break
        G = check_move(G, *mv)
    print('random play', p, 'stages', len(G.orders), 'd', G.d(), 'done' if not G.U[k] else 'stuck', flush=True)
for fn in files:
    Z = json.load(open(fn))
    assert Z['k'] == k and Z['q'] == q
    for play in Z['plays']:
        G = Game(k, q)
        for x, H, nu in play:
            check_state(G)
            nst += 1
            G = check_move(G, x, H, nu)
        print('stored play from', fn, 'checked', flush=True)
print('states', nst, 'checks passed:')
for name in sorted(cnt):
    print('  %-40s %d' % (name, cnt[name]))
