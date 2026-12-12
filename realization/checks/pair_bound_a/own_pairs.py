"""Check A of pair_bound: Lemma 1 (cut intervals, down level, kappa formula), Lemma 2 (persistence, as equality of
the dual operator matrices in a common basis), and the pair data of NOTES.md item 1, with own_blocks.py.
usage: python3 -B own_pairs.py [-v] FILES"""
import sys
from collections import Counter, defaultdict
from itertools import combinations
import numpy as np
from own_blocks import System, P

verbose = '-v' in sys.argv
files = [f for f in sys.argv[1:] if f != '-v']
TOT = Counter()
DEF = defaultdict(list)       # (interior/top, min(kappa, 8)) -> deltas of blocks with q >= 1
SAT = Counter()
pairlog = []
for f in files:
    name = f.split('/')[-1]
    try:
        S = System(f)
    except ValueError as ex:
        print(f'# {name}: skipped ({ex})', flush=True)
        TOT['skipped'] += 1
        continue
    K, n, h = S.K, S.n, S.h
    # ---------- Lemma 1 on every stage: cut levels j = 1..K form [L_s, h_s] (h capped at K), down only at L_s - 1
    Ls = {}
    for s in range(1, n):
        cutl = [j for j in range(1, K + 1) if S.cuts(j, s)]
        if cutl:
            lo, hi = cutl[0], cutl[-1]
            if cutl != list(range(lo, hi + 1)):
                raise RuntimeError(f'{name}: cut levels of {s} not an interval {cutl}')
            if hi != min(h[s], K):
                raise RuntimeError(f'{name}: stage {s} order {h[s]} last cut {hi}')
            Ls[s] = lo
        downl = [j for j in range(1, K) if S.cuts(j + 1, s) and not S.cuts(j, s)]
        exp = [Ls[s] - 1] if (s in Ls and Ls[s] >= 2) else []
        if downl != exp:
            raise RuntimeError(f'{name}: stage {s} down at {downl}, expected {exp}')
        TOT['stages checked (Lemma 1)'] += 1
    # kappa formula for every j <= K-1 and every a
    for j in range(1, K):
        for a in range(0, n):
            kap = S.uval(j + 1, a) - S.uval(j, a) - 1
            f1 = sum(1 for s in range(1, a + 1) if h[s] == j and s in Ls and Ls[s] <= j)
            f2 = sum(1 for s in range(1, a + 1) if s in Ls and Ls[s] == j + 1)
            if kap != f1 - f2:
                raise RuntimeError(f'{name}: kappa formula fails at j={j}, a={a}: {kap} vs {f1}-{f2}')
            TOT['(j, a) checked (kappa formula)'] += 1
    # ---------- levels
    levels = {}
    for k in range(1, K - 1):
        ev, bl = S.level(k)
        levels[k] = (ev, bl)
        for B in bl:
            if B['q'] == 0:
                continue
            TOT['blocks q>=1'] += 1
            TOT['blocks with excess > 0'] += B['excess'] > 0
            TOT['blocks with a pair'] += B['pairs'] > 0
            TOT['sum rank over blocks with a pair'] += B['rank'] if B['pairs'] > 0 else 0
            TOT['sum pairs over blocks with a pair'] += B['pairs']
            if B['pairs'] == 0 and B['rank'] != 0:
                raise RuntimeError('rank > 0 with distinct nodes')
            DEF[('interior' if K - k >= 4 else 'top', min(B['kappa'], 8), name)].append(B['delta'])
            if B['delta'] == 0:
                SAT[(min(B['kappa'], 2), k if B['kappa'] >= 2 else 'any')] += 1
    # ---------- Lemma 2: common intervals of exact blocks at consecutive levels
    for k in range(1, K - 2):
        _, b0 = levels[k]
        _, b1 = levels[k + 1]
        for B in b0:
            if B['q'] == 0:
                continue
            for B1 in b1:
                if B1['q'] == 0:
                    continue
                lo, hi = max(B['a'], B1['a']), min(B['b'], B1['b'])
                if lo >= hi:
                    continue
                n0 = [s for s in B['new'] if lo < s <= hi]
                n1 = [s for s in B1['new'] if lo < s <= hi]
                if n0 != n1:
                    raise RuntimeError(f'{name} k={k}: new stages differ on I: {n0} vs {n1}')
                if not n0:
                    continue
                fb, q = S.quotient_ops(k, lo, hi)
                if q != len(n0):
                    raise RuntimeError('dim of Q_I != number of new stages of I')
                MJ0, Mt0 = S.ops_on(fb, k, lo, hi, k + 1)
                MJ1, Mt1 = S.ops_on(fb, k, lo, hi, k + 2)
                if np.any((MJ0 - MJ1) % P) or np.any((Mt0 - Mt1) % P):
                    raise RuntimeError(f'{name} k={k}: operators on Q_I differ between levels k, k+1')
                TOT['Lemma 2 intervals'] += 1
                TOT['Lemma 2 intervals with J* != 0'] += bool(np.any(MJ0))
                TOT['Lemma 2 intervals with t* not scalar'] += bool(np.any((Mt0 - Mt0[0, 0] * np.eye(q, dtype=np.int64)) % P))
    # ---------- pairs
    classes = defaultdict(list)
    for s in range(1, n):
        classes[S.c[s]].append(s)
    npairs = 0
    for cv, st in classes.items():
        for s1, s2 in combinations(st, 2):
            npairs += 1
            both, same, rkpos, exc = [], [], [], []
            for k in range(1, K - 1):
                ev, bl = levels[k]
                e1, e2 = ev[s1 - 1], ev[s2 - 1]
                if not (e1[1] == 'r' and e1[2] and e2[1] == 'r' and e2[2]):
                    continue
                both.append(k)
                for B in bl:
                    if B['first'] <= s1 and s2 <= B['last']:
                        same.append(k)
                        if B['rk'][cv] > 0:
                            rkpos.append(k)
                            if B['excess'] > 0:
                                exc.append(k)
            TOT['pair-levels both new rho'] += len(both)
            TOT['pair-levels same block'] += len(same)
            TOT['pair-levels rank_c > 0'] += len(rkpos)
            TOT['pair-levels rank_c > 0 and excess'] += len(exc)
            TOT[f'pairs with {len(same)} same-block levels'] += 1
            if same:
                pairlog.append((name, K, s1, s2, h[s1], h[s2], len(st), both, same, rkpos, exc))
                print(f'{name} K={K} class size {len(st)} stages {s1},{s2} orders {h[s1]},{h[s2]}: both new rho at {both}, '
                      f'same block at {same} (K-k = {[K - x for x in same]}), rank_c>0 at {rkpos}, excess at {exc}', flush=True)
    TOT['pairs'] += npairs
    TOT['systems'] += 1
    print(f'# {name}: K={K} n={n} pairs={npairs} running totals {dict(TOT)}', flush=True)

print('TOTAL', dict(TOT))
print('saturated blocks (delta = 0) by (min(kappa,2), level if kappa >= 2):', dict(SAT))
agg = defaultdict(list)
for (pos, kap, name), v in DEF.items():
    agg[(pos, kap)] += v
for key in sorted(agg):
    v = agg[key]
    print('deficiency all systems', key, 'blocks', len(v), 'min', min(v), 'mean %.2f' % (sum(v) / len(v)))
sub = ('wm30.json', 'wm31.json', 'wm33.json', 'wm34.json', 'wm36.json', 's29_B20.json', 'mac29.json')
agg = defaultdict(list)
for (pos, kap, name), v in DEF.items():
    if name in sub:
        agg[(pos, kap)] += v
for key in sorted(agg):
    v = agg[key]
    print('deficiency subset wm30-36,s29,mac29', key, 'blocks', len(v), 'min', min(v), 'mean %.2f' % (sum(v) / len(v)))
