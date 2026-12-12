"""Equal-node pairs of a one-end system followed across levels (pair_bound, step 1).

For a play (A, C, eta) modulo P (or over Q, reduced modulo P), at every level k = 1..K-2:
  - the event of every stage (type A = alpha (order k), B = beta (order k+1), r = rho (order >= k+2), '-' = order < k;
    effect '+' new (cuts U_k), 'd' down (cuts U_(k+1) only), 'o'/'0' nothing),
  - the exact blocks (maximal runs of stages without alpha, beta, down stage), and on each block with q >= 1 the
    operators sigma (from A) and tau (from D) on Q = Z_b/Z_a, built from the definitions as in
    ../checks/block_count_a/lemD_ops.py (copied here as ops_base.py, unchanged),
  - for every node value c of the block: m_c and rank(sigma | G_c).
Then for every pair of stages s1 < s2 with the same node (all pairs inside a node class) and every level:
  status of both stages, same exact block?, rank(sigma|G_c) of that block, the block's excess q - kappa - e.

Fail-fast checks (as in ops_base.py): tau triangular with the nodes on the diagonal and diagonalizable, sigma tau =
tau sigma, sigma^2 = 0, dim ker sigma <= kappa + e, Lemma D.

usage: python3 -B pairs.py [-v] FILE.json ...   (prints per-pair summaries; -v prints the per-level strings)
"""
import sys
import json
from collections import Counter, defaultdict
import numpy as np
import ops_base as ob

P = ob.P


def level_data(path):
    K, A, c, eta = ob.load(path)
    return level_data_arrays(K, A, c, eta)


def level_data_arrays(K, A, c, eta):
    A = np.array(A, dtype=np.int64) % P
    c = np.array(c, dtype=np.int64) % P
    eta = np.array(eta, dtype=np.int64) % P
    n = len(eta)
    F = ob.F_spaces(A, c, eta, K)
    V = [ob.V_space(F[j], n) for j in range(K + 1)]
    Mcols = [eta.copy()]
    for i in range(1, K + 1):
        Mcols.append((c * Mcols[-1] % P) * pow(i, P - 2, P) % P)
    Mmat = np.array(Mcols, dtype=np.int64)

    def nu(w, m):
        return ob.matvec(Mmat[1:m + 1], w)

    # stage orders h_s (largest j with s a last stage of V_j), capped at K; stage 0 excluded
    h = [-1] * n
    for j in range(K + 1):
        for s in V[j]:
            h[s] = max(h[s], j)
    levels = []
    for k in range(1, K - 1):
        Lk, Lk1, Lk2 = set(V[k]), set(V[k + 1]), set(V[k + 2])
        if not Lk1 <= Lk or not Lk2 <= Lk1:
            raise RuntimeError("last stages not nested")
        free = Lk - Lk1
        bst = Lk1 - Lk2
        Zb, Wb = [], []
        zdim, wdim, vdim = [0], [0], [0]
        new, down = set(), set()
        Zup, Wup = {0: []}, {0: []}
        for s in range(1, n):
            zg = wg = False
            if s in V[k]:
                v = nu(V[k][s], k)
                if ob.rank(np.array(Zb + [v])) > len(Zb):
                    Zb.append(v)
                    zg = True
            if s in V[k + 1]:
                v = nu(V[k + 1][s], k + 1)
                if ob.rank(np.array(Wb + [v])) > len(Wb):
                    Wb.append(v)
                    wg = True
            if zg:
                new.add(s)
                if s not in free and not wg:
                    raise RuntimeError("non-free stage: Z grows but W does not")
            if wg and not zg:
                down.add(s)
            Zup[s] = list(Zb)
            Wup[s] = list(Wb)
            vdim.append(vdim[-1] + (1 if s in V[k] else 0))
            zdim.append(len(Zb))
            wdim.append(len(Wb))
        if len(Zb) != k:
            raise RuntimeError(f"level {k}: {len(Zb)} new stages, not k")
        ev = {}
        for s in range(1, n):
            if s not in Lk:
                ev[s] = '-'
                continue
            typ = 'A' if s in free else ('B' if s in bst else 'r')
            eff = '+' if s in new else ('d' if s in down else '0')
            ev[s] = typ + eff
        sep = free | bst | down
        blocks = []
        blk_of = {}
        s = 1
        while s < n:
            if s in sep:
                s += 1
                continue
            a = s - 1
            b = s
            while b + 1 < n and (b + 1) not in sep:
                b += 1
            s = b + 1
            blk_new = sorted(x for x in range(a + 1, b + 1) if x in new)
            q = len(blk_new)
            kap = zdim[a] - wdim[a]
            if kap != zdim[b] - wdim[b]:
                raise RuntimeError("kappa changes inside an exact block")
            Xb = (vdim[b] - zdim[b]) > 0
            e = 0
            if Wup[b]:
                e1 = np.zeros(k + 1, dtype=np.int64)
                e1[0] = 1
                e = 1 if ob.rank(np.array(Wup[b] + [e1])) == len(Wup[b]) else 0
            if e > int(Xb):
                raise RuntimeError("e = 1 with X(b) = 0")
            bid = len(blocks)
            for x in range(a + 1, b + 1):
                blk_of[x] = bid
            rec = dict(a=a, b=b, q=q, kappa=kap, e=e, X=int(Xb), new=blk_new, rk={}, m={}, rank=0)
            blocks.append(rec)
            if q == 0:
                continue
            Za = Zup[a]
            xs = []
            for st in blk_new:
                if st not in V[k + 1]:
                    raise RuntimeError("new non-free stage without a row of V_(k+1)")
                xs.append(nu(V[k + 1][st], k + 1))
            ys = [x[:k].copy() for x in xs]
            basis = Za + ys
            if ob.rank(np.array(basis)) != len(basis):
                raise RuntimeError("Q basis dependent")

            def coords(v):
                co = ob.solve_coords(basis, v)
                if co is None:
                    raise RuntimeError("image not in Z_b")
                return co[len(Za):]

            sig = np.array([coords(x[1:k + 1].copy()) for x in xs], dtype=np.int64).T % P
            tau = np.array([coords((x[1:k + 1] * np.arange(2, k + 2, dtype=np.int64)) % P) for x in xs],
                           dtype=np.int64).T % P
            nodes = [int(c[st]) for st in blk_new]
            for i in range(q):
                for j in range(i):
                    if tau[i, j] % P:
                        raise RuntimeError("tau not upper triangular")
                if tau[i, i] % P != nodes[i] % P:
                    raise RuntimeError("diagonal of tau != node")
            mm = lambda X, Y: np.array((X.astype(object).dot(Y.astype(object))) % P, dtype=np.int64)
            if np.any((mm(sig, tau) - mm(tau, sig)) % P) or np.any(mm(sig, sig) % P):
                raise RuntimeError("sigma tau != tau sigma or sigma^2 != 0")
            mult = Counter(nodes)
            I = np.eye(q, dtype=np.int64)
            rsum = 0
            for cv, m in mult.items():
                Gc = ob.nullspace((tau - cv * I) % P, q)
                if len(Gc) != m:
                    raise RuntimeError("tau not diagonalizable")
                r = ob.rank(mm(sig, Gc.T).T) if m > 1 else 0
                if r > m // 2:
                    raise RuntimeError("rank(sigma|G_c) > floor(m_c/2)")
                rec['rk'][cv] = r
                rec['m'][cv] = m
                rsum += r
            rk = ob.rank(sig.T)
            if rk != rsum:
                raise RuntimeError("rank sigma != sum over eigenspaces")
            if q - rk > kap + e:
                raise RuntimeError("dim ker sigma > kappa + e")
            pairs = sum(m // 2 for m in mult.values())
            if q > kap + e + pairs:
                raise RuntimeError("Lemma D violated")
            rec['rank'] = rk
            rec['sig'] = sig
            rec['tau'] = tau
            rec['nodes'] = nodes
        levels.append(dict(k=k, ev=ev, blocks=blocks, blk_of=blk_of, g=len(free), h=len(bst)))
    return K, n, [int(x) for x in c], h, levels


def pair_table(K, n, c, h, levels):
    """Per pair (s1, s2) with c[s1] == c[s2], s1 < s2, both > 0: per-level records."""
    byc = defaultdict(list)
    for s in range(1, n):
        byc[c[s]].append(s)
    out = []
    for cv, ss in byc.items():
        if len(ss) < 2:
            continue
        for i in range(len(ss)):
            for j in range(i + 1, len(ss)):
                s1, s2 = ss[i], ss[j]
                recs = []
                for L in levels:
                    k = L['k']
                    e1, e2 = L['ev'][s1], L['ev'][s2]
                    same = (s1 in L['blk_of'] and s2 in L['blk_of'] and L['blk_of'][s1] == L['blk_of'][s2])
                    both_new = (e1 == 'r+' and e2 == 'r+')
                    rkc = exc = None
                    if same and both_new:
                        B = L['blocks'][L['blk_of'][s1]]
                        rkc = B['rk'].get(cv, 0)
                        exc = B['q'] - B['kappa'] - B['e']
                    recs.append(dict(k=k, e1=e1, e2=e2, same=same, both=both_new, rkc=rkc, exc=exc))
                out.append(dict(c=cv, s1=s1, s2=s2, h1=h[s1], h2=h[s2], mult=len(ss), recs=recs))
    return out


def cut_interval(levels, s):
    """Levels at which stage s is new (cuts U_k), and at which it is down."""
    newl = [L['k'] for L in levels if L['ev'][s].endswith('+')]
    downl = [L['k'] for L in levels if L['ev'][s].endswith('d')]
    return newl, downl


def main(args):
    verbose = False
    if args and args[0] == '-v':
        verbose = True
        args = args[1:]
    tot = Counter()
    hist_both = Counter()
    hist_rank = Counter()
    hist_exc = Counter()
    for f in args:
        try:
            K, n, c, h, levels = level_data(f)
        except ValueError as ex:
            print(f"# {f}: skipped ({ex})")
            continue
        name = f.split('/')[-1]
        # sanity: the cut levels of each stage form an interval [L_s, h_s] (new levels upward closed below h_s)
        for s in range(1, n):
            newl, downl = cut_interval(levels, s)
            if newl:
                lo, hi = min(newl), max(newl)
                if newl != list(range(lo, hi + 1)):
                    raise RuntimeError(f"{name}: new levels of stage {s} not an interval: {newl}")
                if hi != min(h[s], K - 2):
                    raise RuntimeError(f"{name}: stage {s} with order {h[s]} last new at {hi}")
            if len(downl) > 1:
                raise RuntimeError(f"{name}: stage {s} down at several levels {downl}")
            if newl and downl and downl[0] != min(newl) - 1:
                raise RuntimeError(f"{name}: stage {s} down at {downl} but first new at {min(newl)}")
        pt = pair_table(K, n, c, h, levels)
        npairs_file = 0
        for pr in pt:
            nb = sum(1 for r in pr['recs'] if r['both'])
            ns = sum(1 for r in pr['recs'] if r['both'] and r['same'])
            nr = sum(1 for r in pr['recs'] if r['rkc'])
            ne = sum(1 for r in pr['recs'] if r['rkc'] and r['exc'] > 0)
            hist_both[ns] += 1
            hist_rank[nr] += 1
            hist_exc[ne] += 1
            tot['pairs'] += 1
            tot['pair-levels both new rho'] += nb
            tot['pair-levels both new rho, same exact block'] += ns
            tot['pair-levels rank(sigma|G_c) > 0'] += nr
            tot['pair-levels with excess'] += ne
            if ns or verbose:
                npairs_file += 1
                lv = [r['k'] for r in pr['recs'] if r['both'] and r['same']]
                lr = [r['k'] for r in pr['recs'] if r['rkc']]
                le = [r['k'] for r in pr['recs'] if r['rkc'] and r['exc'] > 0]
                print(f"{name} K={K} node-class size {pr['mult']} stages {pr['s1']},{pr['s2']} orders "
                      f"{pr['h1']},{pr['h2']}: both new rho {nb}, same block at {lv}, rank>0 at {lr}, excess at {le}")
                if verbose:
                    print("    ", " ".join(f"{r['k']}:{r['e1']}{r['e2']}{'=' if r['same'] else '|'}"
                                         f"{'' if r['rkc'] is None else 'R' + str(r['rkc'])}" for r in pr['recs']))
        print(f"# {name}: K = {K}, n = {n}, equal-node pairs (all pairs in node classes) {len(pt)}")
        sys.stdout.flush()
    print("TOTAL", dict(tot))
    print("histogram: levels per pair with both new rho in one exact block:", sorted(hist_both.items()))
    print("histogram: levels per pair with rank(sigma|G_c) > 0:", sorted(hist_rank.items()))
    print("histogram: levels per pair with rank > 0 and block excess:", sorted(hist_exc.items()))


if __name__ == '__main__':
    main(sys.argv[1:])
