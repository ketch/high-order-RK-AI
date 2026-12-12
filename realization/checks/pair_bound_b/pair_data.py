"""pair_data.py (check B of realization/pair_bound/NOTES.md): independent recomputation of the data of Sections 1 and 2.

Uses only check B of block_count's own block code (checks/block_count_b/blk_own.py, la.py: U_j(s) from (A, C, eta) by
rank formulas, events, exact blocks, Lemma D proof steps with fail-fast checks), not the pair_bound author's programs.

Per system:
  Lemma 1: for every stage s >= 1, the set of levels j (1..K) at which s cuts U_j is an interval [L_s, h_s] (or empty),
           and the levels at which s is down (cuts U_(j+1) but not U_j, j+1 <= h_s) are exactly {L_s - 1} (if L_s >= 2).
           kappa formula: kappa_j(s) = #{t <= s: h_t = j, L_t <= j} - #{t <= s: L_t = j+1} for all j < K, s.
  Pairs:   every pair s1 < s2 (s1 >= 1) with equal nodes; the levels k (2..K-2, as in blk_own) at which both are new
           stages of one exact block; there: rank of J (dual of S) on the node's eigenspace, the block's q, kappa, exact e,
           excess q - kappa - e.
  Lemma 2: for consecutive levels k, k+1 and every exact block B at k and B' at k+1 whose stage ranges (a, b] meet in an
           interval I = (a', b'] containing a new stage: (i) the new stages of I agree at both levels; (ii) the invariants of
           (J, t) on Q*_I = U_k(a')/U_k(b') and on U_(k+1)(a')/U_(k+1)(b') agree: dim, rank J, eigenvalue multiset of t,
           rank of J on each eigenspace.
usage: python3 -B pair_data.py OUT.json FILES...
"""
import sys
import json
import time
from collections import Counter, defaultdict
import numpy as np
sys.path.insert(0, '../block_count_b')
import blk_own
import la


def qstar(S, k, a, b, nodes_key, newst):
    """invariants of (J, t) on Q* = U_k(a)/U_k(b) (q = number of new stages in (a, b]); raises on failed structure."""
    F = S.F
    Uka, Ukb = S.Ubasis(k, a), S.Ubasis(k, b)
    U1a, U1b = S.Ubasis(k + 1, a), S.Ubasis(k + 1, b)
    q = len(newst)
    if Uka.shape[0] - Ukb.shape[0] != q or U1a.shape[0] - U1b.shape[0] != q:
        raise RuntimeError("q differs from drops")
    comp, cur = [], Ukb
    for i in range(Uka.shape[0]):
        cand = np.concatenate([cur, Uka[i:i + 1]], axis=0)
        if la.rank(F, cand) > cur.shape[0]:
            cur = cand
            comp.append(i)
    Ub = Uka[comp]
    M = np.concatenate([Ub, U1b], axis=0)
    if la.rank(F, M) != M.shape[0] or M.shape[0] != U1a.shape[0]:
        raise RuntimeError("not an isomorphism")
    Xj = la.solve_rows(F, M, S.J(Ub))[:, :q]
    Xt = la.solve_rows(F, M, S.T(Ub))[:, :q]
    mult = Counter(nodes_key[s] for s in newst)
    rk = {}
    for c, m in mult.items():
        Mc = F.red(Xt - F.mul_scalar_rows(F.eye(q), c))
        Kc = la.left_kernel(F, Mc)
        if Kc.shape[0] != m:
            raise RuntimeError("eigenspace dimension != multiplicity")
        rk[c] = la.rank(F, F.matmul(Kc, Xj))
    return dict(q=q, rankJ=la.rank(F, Xj), mult=dict(mult), rk=rk)


def analyze(path):
    t0 = time.time()
    d, F, K, A, c, eta, orders = blk_own.load(path, la.Fp(blk_own.P_DEFAULT))
    S = blk_own.System(F, K, A, c, eta)
    if S.h != orders:
        diff = [(s, orders[s], S.h[s]) for s in range(len(orders)) if orders[s] != S.h[s]]
        if 'inserted' not in d:
            raise RuntimeError(f"orders differ: {diff}")
        # constructed systems: env records the order requested for a stage; the system may give a higher one.
        # The recomputed orders (from A, C, eta) are used, as in the author's analysis.
        print(f"   note {path.split('/')[-1]}: stored order != recomputed order at (stage, stored, recomputed) {diff}", flush=True)
    n = S.n
    nodes_key = [int(v) % F.p for v in c]
    h = S.h
    # Lemma 1
    cut = {}
    L = {}
    for s in range(1, n):
        cs = [j for j in range(1, K + 1) if j <= h[s] and S.xdim(j, s - 1) - S.xdim(j, s) == 1]
        for j in range(1, K + 1):
            if j > h[s] and S.xdim(j, s - 1) != S.xdim(j, s):
                raise RuntimeError("stage cuts above its order")
        if cs:
            if cs != list(range(cs[0], h[s] + 1)):
                raise RuntimeError(f"{path} stage {s}: cut levels {cs} not an interval ending at h = {h[s]}")
            L[s] = cs[0]
        cut[s] = cs
        downs = [j for j in range(1, K) if j + 1 <= h[s] and S.xdim(j + 1, s - 1) - S.xdim(j + 1, s) == 1
                 and S.xdim(j, s - 1) == S.xdim(j, s)]
        exp = [L[s] - 1] if cs and L[s] >= 2 else []
        if downs != exp:
            raise RuntimeError(f"{path} stage {s}: down levels {downs}, expected {exp}")
    for j in range(1, K):
        for s in range(0, n):
            kap = S.xdim(j + 1, s) - S.xdim(j, s) - 1
            f = sum(1 for t in range(1, s + 1) if h[t] == j and t in L and L[t] <= j) - \
                sum(1 for t in range(1, s + 1) if t in L and L[t] == j + 1)
            if kap != f:
                raise RuntimeError(f"{path}: kappa formula fails at j={j}, s={s}: {kap} vs {f}")
    # blocks per level
    blocks = {}
    for k in range(2, K - 1):
        ev = blk_own.level_events(S, k)
        bl = blk_own.exact_blocks(ev)
        for B in bl:
            inv = qstar(S, k, B['a'], B['b'], nodes_key, B['new'])
            U1b = S.Ubasis(k + 1, B['b'])
            B['e'] = 1 if F.iszero(U1b[:, 1]) else 0
            B['inv'] = inv
        blocks[k] = bl
    # pairs
    classes = defaultdict(list)
    for s in range(1, n):
        classes[nodes_key[s]].append(s)
    pairs = []
    for cval, ss in classes.items():
        for i in range(len(ss)):
            for j in range(i + 1, len(ss)):
                s1, s2 = ss[i], ss[j]
                lv = []
                for k, bl in blocks.items():
                    for B in bl:
                        if s1 in B['new'] and s2 in B['new']:
                            exc = B['inv']['q'] - B['kappa'] - B['e']
                            lv.append(dict(k=k, rank_c=B['inv']['rk'][cval], q=B['inv']['q'], kappa=B['kappa'], e=B['e'],
                                           excess=exc, m_c=B['inv']['mult'][cval]))
                rho1 = [k for k in range(2, K - 1) if k in cut[s1] and k <= h[s1] - 2]
                rho2 = [k for k in range(2, K - 1) if k in cut[s2] and k <= h[s2] - 2]
                pairs.append(dict(s1=s1, s2=s2, h=(h[s1], h[s2]), class_size=len(ss), common_rho=sorted(set(rho1) & set(rho2)),
                                  same_block=lv))
    # Lemma 2
    per = Counter()
    for k in range(2, K - 2):
        for B in blocks[k]:
            for B2 in blocks[k + 1]:
                a1, b1 = max(B['a'], B2['a']), min(B['b'], B2['b'])
                if a1 >= b1:
                    continue
                n1 = [s for s in B['new'] if a1 < s <= b1]
                n2 = [s for s in B2['new'] if a1 < s <= b1]
                if not n1 and not n2:
                    continue
                if n1 != n2:
                    raise RuntimeError(f"{path}: Lemma 2(i) fails at k={k}, I=({a1},{b1}]: {n1} vs {n2}")
                i1 = qstar(S, k, a1, b1, nodes_key, n1)
                i2 = qstar(S, k + 1, a1, b1, nodes_key, n2)
                if i1 != i2:
                    raise RuntimeError(f"{path}: Lemma 2(ii) invariants differ at k={k}, I=({a1},{b1}]: {i1} vs {i2}")
                per['intervals'] += 1
                if i1['rankJ'] > 0:
                    per['intervals with rank > 0'] += 1
                if any(m >= 2 for m in i1['mult'].values()):
                    per['intervals with a repeated D-entry'] += 1
    ins = None
    if 'inserted' in d:
        s1, s2 = d['inserted']
        pr = [p for p in pairs if (p['s1'], p['s2']) == (s1, s2)]
        ins = dict(s1=s1, s2=s2, h=(h[s1], h[s2]), cut1=cut[s1], cut2=cut[s2],
                   common_rho=pr[0]['common_rho'] if pr else None, same_block=pr[0]['same_block'] if pr else None,
                   rho1=[k for k in cut[s1] if k <= h[s1] - 2], rho2=[k for k in cut[s2] if k <= h[s2] - 2],
                   u_at_a=[S.xdim(j, s1 - 1) for j in range(1, K + 1)], meta=d.get('meta'))
    return dict(file=path.split('/')[-1], K=K, n=n, pairs=pairs, persist=dict(per), secs=time.time() - t0,
                nblocks=sum(len(v) for v in blocks.values()), inserted=ins)


def main():
    out = sys.argv[1]
    res = []
    tot = Counter()
    for f in sys.argv[2:]:
        r = analyze(f)
        res.append(r)
        c = Counter()
        c['pairs'] = len(r['pairs'])
        for p in r['pairs']:
            nl = len(p['same_block'])
            c[f'pairs with same-block levels={nl}'] += 1
            c['pair-levels both rho-new'] += len(p['common_rho'])
            c['pair-levels same block'] += nl
            c['pair-levels same block rank>0'] += sum(1 for x in p['same_block'] if x['rank_c'] > 0)
            c['pair-levels same block excess>0'] += sum(1 for x in p['same_block'] if x['excess'] > 0)
            c['pair-levels same block rank>0 and excess>0'] += sum(1 for x in p['same_block'] if x['excess'] > 0 and x['rank_c'] > 0)
            for x in p['same_block']:
                c[f"same-block level at K-k={r['K'] - x['k']}"] += 1
        for kk, v in r['persist'].items():
            c['Lemma2 ' + kk] += v
        c['blocks'] = r['nblocks']
        tot.update(c)
        print(f"{r['file']}: K={r['K']} n={r['n']} {dict(c)} {r['secs']:.1f}s", flush=True)
        if r['inserted']:
            I = r['inserted']
            c['inserted: rho-new levels s1'] += len(I['rho1'])
            c['inserted: common rho-new levels'] += len(I['common_rho'] or [])
            c['inserted: same-block levels'] += len(I['same_block'] or [])
            m = I['meta']
            agree = (list(m['author_orders']) == list(I['h'])) and (m['author_new_levels'][0] == [k for k in I['cut1'] if k <= r['K'] - 2]) \
                and (m['author_new_levels'][1] == [k for k in I['cut2'] if k <= r['K'] - 2]) and (len(m['author_same_block']) == len(I['same_block'] or []))
            c['inserted: agrees with author analysis'] += int(agree)
            print('   inserted', I['s1'], I['s2'], 'orders', I['h'], 'cut levels', I['cut1'], I['cut2'], 'rho-new', I['rho1'], I['rho2'],
                  'u_j(a) j=1..K', I['u_at_a'], 'agree', agree, flush=True)
        for p in r['pairs']:
            if p['same_block'] or len(p['common_rho']) >= 2:
                print('   pair', p['s1'], p['s2'], 'orders', p['h'], 'class', p['class_size'], 'common rho', p['common_rho'],
                      'same block', [(x['k'], x['rank_c'], x['q'], x['kappa'], x['e'], x['excess']) for x in p['same_block']], flush=True)
    print('TOTAL', dict(sorted(tot.items())))
    with open(out, 'x') as fh:
        json.dump(res, fh, default=str)


if __name__ == '__main__':
    main()
