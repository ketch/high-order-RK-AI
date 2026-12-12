"""Own dynamic program for check A of pair_bound NOTES.md Section 4.1 (written from the description of the count in
../../block_count/bounds_big.py's docstring and ../../pair_bound/NOTES.md 4.1; the per-level tables N(g,h) are READ from
../../block_count/res/{stored,bud0}_S80_K2500.json (data reader only; the DP and the stage-bound formula are own code).

Model: increments g_k = d_(k+1) - d_k >= 2 for k >= 5, d_5 = START (5, or 7 for the odd-order variant).
The pair (g_k, g_(k+1)) = (g, h) at level k is allowed iff
   not (g, h) = (2, 2) with k >= 8, not (g, h) = (2, 3) with k >= 13,  k + 1 <= (g+h)^2 + 3(g+h) + 1,  k <= Ngen(g, h),
   and its excess cost e = max(0, k - N0(g, h)) is <= RLEV; the costs summed over the levels are <= BTOT.
   (Ngen = N0 = infinity outside the stored tables, as in the count.)
Floors d_9 >= 14, d_10 >= 17.  d_K = least over sequences (pair rules at levels 5..K-2).
Stage bound: q = p // 2; p even: q + 1 + d_q + d_(q-1); p odd: q + 1 + d_q + min(1 + d_q, d7_q).
Increments are restricted to <= G in the DP; the result equals the unrestricted minimum when the least d_K found is
< START + 2 (K - 6) + G + 1 (a sequence with an increment > G has d_K at least that); G is doubled until this holds.
usage: python3 -B own_dp.py control PMAX | table P "pi ..." "L ..." | general P "L ..."
"""
import sys
import json
from pathlib import Path
import numpy as np

RES = Path(__file__).resolve().parent.parent.parent / 'block_count' / 'res'
INF = 10 ** 12
FLOORS = {9: 14, 10: 17}


def tables():
    return json.load(open(RES / 'stored_S80_K2500.json')), json.load(open(RES / 'bud0_S80_K2500.json'))


def ext(T, G):
    A = np.array(T, dtype=np.int64)
    A[A >= 10 ** 9] = INF
    out = np.full((G + 1, G + 1), INF, dtype=np.int64)
    m = min(A.shape[0], G + 1)
    out[:m, :m] = A[:m, :m]
    return out


def masks(Ng, N0, G, k, rlev):
    g = np.arange(G + 1)[:, None]
    h = np.arange(G + 1)[None, :]
    s = g + h
    M = (g >= 2) & (h >= 2) & (k + 1 <= s * s + 3 * s + 1) & (k <= Ng)
    if k >= 8:
        M[2, 2] = False
    if k >= 13:
        M[2, 3] = False
    E = np.maximum(0, k - N0)
    M &= E <= rlev
    return M, E


def prune(states):
    """states: dict key -> set of d; keep every d < 17 and the least d >= 17 (later rules see d only through the
    floors d_9 >= 14, d_10 >= 17)"""
    out = {}
    for key, D in states.items():
        lo = sorted(x for x in D if x < 17)
        hi = [x for x in D if x >= 17]
        out[key] = set(lo + ([min(hi)] if hi else []))
    return out


def least_d(Ng0, N00, start, K, rlev, btot, G):
    """least d_K' for K' = 5..K under per-level budget rlev and total btot (btot = None: no total budget)"""
    Ng, N0 = ext(Ng0, G), ext(N00, G)
    B = 0 if btot is None else btot
    res = {5: start, 6: start + 2}
    states = {(g, 0): {start + g} for g in range(2, G + 1)}
    k = 5
    while k + 2 <= min(K, 10):
        M, E = masks(Ng, N0, G, k, rlev)
        new = {}
        for (g, b), D in states.items():
            for h in np.nonzero(M[g])[0]:
                e = 0 if btot is None else int(E[g, h])
                if b + e > B:
                    continue
                for d in D:
                    if d + h >= FLOORS.get(k + 2, 0):
                        new.setdefault((int(h), b + e), set()).add(d + int(h))
        states = prune(new)
        res[k + 2] = min(min(D) for D in states.values())
        k += 1
    best = np.full((G + 1, B + 1), INF, dtype=np.int64)
    for (g, b), D in states.items():
        best[g, b] = min(best[g, b], min(D))
    hv = np.arange(G + 1)
    while k + 2 <= K:
        M, E = masks(Ng, N0, G, k, rlev)
        if btot is None:
            cand = np.where(M, best[:, 0][:, None], INF).min(axis=0) + hv
            cand[cand >= INF] = INF
            best = cand[:, None]
        else:
            nb = np.full_like(best, INF)
            alive = np.nonzero(best.min(axis=1) < INF)[0]
            for g in alive:
                hs = np.nonzero(M[g])[0]
                for h in hs:
                    e = int(E[g, h])
                    if e > B:
                        continue
                    np.minimum(nb[h, e:], best[g, :B + 1 - e] + h, out=nb[h, e:])
            nb[nb >= INF] = INF
            best = nb
        res[k + 2] = int(best.min())
        k += 1
    return res


def certified(Ng, N0, start, K, rlev, btot, G0):
    G = G0
    while True:
        res = least_d(Ng, N0, start, K, rlev, btot, G)
        if all(v < start + 2 * (KK - 6) + G + 1 for KK, v in res.items() if KK >= 6):
            return res, G
        G *= 2


def bound(p, Ng, N0, rlev, btot, cache, G0=40):
    q = p // 2
    key = (q, rlev, btot)
    if key not in cache:
        D5, G5 = certified(Ng, N0, 5, q, rlev, btot, G0)
        D7, G7 = certified(Ng, N0, 7, q, rlev, btot, G0)
        cache[key] = (D5, D7)
    D5, D7 = cache[key]
    return q + 1 + D5[q] + (D5[q - 1] if p % 2 == 0 else min(1 + D5[q], D7[q]))


def main():
    Tg, T0 = tables()
    Ng, N0 = Tg['T'], T0['T']
    mode = sys.argv[1]
    BIG = 10 ** 9
    if mode == 'control':
        PM = int(sys.argv[2])
        q = PM // 2
        b3 = json.load(open(RES / 'bud3_S80_K2500.json'))
        refs = {'bud0': T0['R'], 'general': Tg['R'], 'bud3': b3['R']}
        out = {}
        bad = 0
        for name, rl in (('bud0', 0), ('general', BIG), ('bud3', 3)):
            D5, G5 = certified(Ng, N0, 5, q, rl, None, 64)
            D7, G7 = certified(Ng, N0, 7, q, rl, None, 64)
            print(name, 'certified with G =', G5, G7, flush=True)
            for p in range(20, PM + 1):
                qq = p // 2
                v = qq + 1 + D5[qq] + (D5[qq - 1] if p % 2 == 0 else min(1 + D5[qq], D7[qq]))
                out[(name, p)] = v
                if v != refs[name][str(p)]:
                    bad += 1
                    print('MISMATCH', name, p, v, refs[name][str(p)])
        print(f'control p = 20..{PM}: mismatches {bad}')
        eq = [p for p in range(20, PM + 1) if out[('bud0', p)] == out[('general', p)]]
        print('orders with bud0 = general (own DP):', eq)
        for p in range(30, 41):
            print('p', p, 'general', out[('general', p)], 'bud0', out[('bud0', p)], 'bud3', out[('bud3', p)])
        return
    if mode == 'table':
        p = int(sys.argv[2])
        pis = [int(x) for x in sys.argv[3].split()]
        Ls = [int(x) for x in sys.argv[4].split()]
        cache = {}
        print('p', p, 'general', bound(p, Ng, N0, BIG, None, cache), 'distinct', bound(p, Ng, N0, 0, None, cache), flush=True)
        for pi in pis:
            row = [bound(p, Ng, N0, pi, L * pi, cache) for L in Ls]
            print('p', p, 'pi', pi, 'L', Ls, '->', row, 'per level only', bound(p, Ng, N0, pi, None, cache), flush=True)
        return
    if mode == 'general':
        p = int(sys.argv[2])
        Ls = [int(x) for x in sys.argv[3].split()]
        cache = {}
        n0 = bound(p, Ng, N0, BIG, None, cache)
        print('p', p, 'general count', n0, flush=True)
        for L in Ls:
            f = lambda n: n >= bound(p, Ng, N0, n // 2, L * (n // 2), cache)
            lo, hi = n0, 3 * n0
            if not f(hi):
                raise RuntimeError('upper end too small')
            while lo < hi:
                mid = (lo + hi) // 2
                if f(mid):
                    hi = mid
                else:
                    lo = mid + 1
            if lo > n0 and f(lo - 1):
                raise RuntimeError('bisection inconsistent')
            print('p', p, 'L', L, 'least consistent n', lo, flush=True)
        return


if __name__ == '__main__':
    main()
