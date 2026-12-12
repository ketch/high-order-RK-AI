"""Adversarial search for long and recurring exact blocks at level k in actual plays (row model modulo P, env.py).

Start: a stored play replayed up to its last alpha at level k (end of the ascent at level k). Then a randomized
depth-first greedy builds, block by block, sequences of stages that are
  - "block moves": chain(y, m, H) with H >= k+2, every stage new at level k (kappa unchanged), or
  - "preparation moves": stages with order >= k+2 that do not cut U_(k+1) (nothing at level k; allowed inside
    an exact block, they only change higher levels), at most PREP in a row,
and between blocks one beta (order exactly k+1, new at level k). Candidate nodes at each step: NF fresh random
nodes, all special nodes of env.State.special_nodes(m, H), and up to NE earlier nodes (repeated nodes; the row
model checks Lemma A). The move with the most new stages at level k is taken (ties at random); restarts with
other seeds give other plays. Reported per block: kappa, X, q, the number of equal-node pairs among its new
stages, and the bounds kappa + X (Lemma D, distinct nodes) and 2 kappa + X (L1). Any q > kappa + X + pairs
or q > 2 kappa + X is a violation of a proved lemma and stops the program (fail fast).
[M]: exact computation modulo P = 2147483579; the search is heuristic (absence of long blocks is not a proof).
Usage: python3 -B adv2.py PLAY.json k NBETA SEED [mmax=2 NF=3 NE=6 PREP=2 jA=0]  (jA: start after the jA-th alpha at level k; 0 = last)
"""
import json
import sys
from collections import Counter
import numpy as np
from env import State, P


def replay(d, upto, rng):
    S = State(int(d['k']), rng)
    for s in range(1, upto):
        H = int(d['orders'][s])
        if S.add_stage(int(d['nodes'][s]), H, np.array(d['NU'][s][:H + 1], dtype=np.int64), extend=False) is None:
            raise RuntimeError(f"replay failed at stage {s}")
    return S


def dims(S, k):
    return S.U(k).shape[0], S.U(k + 1).shape[0]


def candidates(S, k, mmax, NF, NE, rng, prep_ok):
    K = S.k
    x0, u0 = dims(S, k)
    out = []
    earlier = list(dict.fromkeys(S.c[1:]))
    rng.shuffle(earlier)
    for H in range(k + 2, K + 1):
        for m in range(1, mmax + 1):
            if H + m - 1 > K:
                continue
            ys = [int(rng.integers(2, P)) for _ in range(NF)]
            try:
                ys += [int(y) for y in S.special_nodes(m, H)]
            except Exception:
                pass
            ys += earlier[:NE]
            for y in ys:
                T = S.chain(y, m, H)
                if T is None:
                    continue
                x1, u1 = dims(T, k)
                if x0 - x1 == m and u0 - u1 == m:
                    out.append((m, 'blk', T, y, m, H, y in S.c))
                elif prep_ok and x1 == x0 and u1 == u0:
                    out.append((0, 'prep', T, y, m, H, y in S.c))
    return out


def run(d, k, nbeta, seed, mmax, NF, NE, PREP, jA=0):
    rng = np.random.default_rng(seed)
    h = [int(a) for a in d['orders']]
    alist = [s for s in range(1, len(h)) if h[s] == k]
    lastA = alist[jA - 1] if jA > 0 else alist[-1]   # start after the jA-th alpha at level k (0: the last)
    if jA < 0:
        lastA = -jA - 1   # jA = -s0: replay the stages before s0 (positive control)
    # X at level k after the prefix
    T0 = State(int(d['k']), rng)
    X = 0
    for s in range(1, lastA + 1):
        x0, u0 = dims(T0, k)
        T0.add_stage(int(d['nodes'][s]), h[s], np.array(d['NU'][s][:h[s] + 1], dtype=np.int64), extend=False)
        x1, u1 = dims(T0, k)
        if (h[s] == k and x1 == x0) or (h[s] > k and x1 == x0 and u1 < u0):
            X = 1
    S = T0
    x, u = dims(S, k)
    print(f"# level {k}: replayed {lastA + 1} stages, x = {x}, kappa = {u - x - 1}, X = {X}", flush=True)
    res = []
    for blk in range(nbeta + 1):
        kap = dims(S, k)[1] - dims(S, k)[0] - 1
        q, nprep, newstages, log = 0, 0, [], []
        while dims(S, k)[0] > 0:
            C = candidates(S, k, mmax, NF, NE, rng, nprep < PREP)
            blkm = [c for c in C if c[1] == 'blk']
            if blkm:
                best = max(c[0] for c in blkm)
                pick = [c for c in blkm if c[0] == best]
                c = pick[int(rng.integers(len(pick)))]
                nprep = 0
            elif C:
                c = C[int(rng.integers(len(C)))]
                nprep += 1
            else:
                break
            m, kind, T, y, mm, H, rep = c
            n0 = S.n
            S = T
            if kind == 'blk':
                q += m
                newstages += list(range(n0, S.n))
            log.append((kind, mm, H, 'rep' if rep else ''))
        mult = Counter(S.c[s] for s in newstages)
        pairs = sum(v // 2 for v in mult.values())
        print(f"block {blk}: kappa = {kap}, X = {X}, q = {q}, pairs = {pairs}, kappa+X = {kap + X}, "
              f"2kappa+X = {2 * kap + X}, moves = {log}", flush=True)
        if q > min(kap + X + pairs, 2 * kap + X):
            raise RuntimeError("violation of Lemma D or L1")
        res.append((kap, X, q, pairs))
        if blk == nbeta or dims(S, k)[0] == 0:
            break
        ok = False
        for _ in range(40):
            y = int(rng.integers(2, P))
            V = S.chain_space(y, 1, k + 1)
            if V.shape[0] == 0:
                continue
            T = S.copy()
            if T.add_stage(y, k + 1, S.randvec(V), extend=False) is None:
                continue
            if dims(S, k)[0] - dims(T, k)[0] == 1:
                S, ok = T, True
                break
        if not ok:
            # try special nodes for the beta
            try:
                for y in S.special_nodes(1, k + 1):
                    V = S.chain_space(int(y), 1, k + 1)
                    if V.shape[0] == 0:
                        continue
                    T = S.copy()
                    if T.add_stage(int(y), k + 1, S.randvec(V), extend=False) is not None and dims(S, k)[0] - dims(T, k)[0] == 1:
                        S, ok = T, True
                        break
            except Exception:
                pass
        if not ok:
            print("  no new beta found; stop", flush=True)
            break
        print(f"  beta added: x = {dims(S, k)[0]}, kappa = {dims(S, k)[1] - dims(S, k)[0] - 1}", flush=True)
    return res


def main():
    path, k, nbeta, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    mmax, NF, NE, PREP, jA = [int(a) for a in (sys.argv[5:10] + ['2', '3', '6', '2', '0'][len(sys.argv[5:10]):])]
    d = json.load(open(path))
    run(d, k, nbeta, seed, mmax, NF, NE, PREP, jA)


if __name__ == '__main__':
    main()
