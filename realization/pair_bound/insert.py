"""Insertion experiment (pair_bound, step 3): can one equal-node pair produce excess at several levels?

A stored play (A, C, eta, functionals NU, orders) is replayed up to stage a; then a chain pair is inserted (env.State.chain
with m = 2: functionals psi o J and psi at one node y, orders H and >= H+1), and the remaining stages a+1..n-1 of the
play are added again with their stored node, order and functional. Inserting stages never invalidates the Lemma A
conditions of later stages (the spaces of available functionals only grow; the inserted node is fresh or, with
--earlier, an earlier node, in which case the vanishing condition of later same-node stages is checked by add_stage),
so the result is again an admissible system (checked: every level has exactly k new stages, U_K killed).
For the inserted pair (stages a+1, a+2) the program reports the levels k at which both are new rho stages in one exact
block, rank(sigma | G_y) there, and the block's q, kappa, e (excess = q - kappa - e > 0).

usage: python3 -B insert.py PLAY.json SEED [amin amax] [--earlier] [--special]
"""
import sys
import json
import numpy as np
import env
from env import State, P
import pairs


def replay(d, upto, rng):
    S = State(int(d['k']), rng)
    for s in range(1, upto):
        H = int(d['orders'][s])
        if S.add_stage(int(d['nodes'][s]), H, np.array(d['NU'][s][:H + 1], dtype=np.int64), extend=False) is None:
            raise RuntimeError(f"replay failed at stage {s}")
    return S


_orig_pred = State._predecessors


def _pred_excl(self, y, H, nu):
    """as State._predecessors, but the rows of the inserted stages (self.excl) are not used for sigma and alpha of the
    re-added stages; this reproduces the original play's rows on the original stages, so the vanishing conditions of
    later repeated-node stages hold again (any solution of Lemma A is valid)."""
    excl = getattr(self, 'excl', None)
    if not excl:
        return _orig_pred(self, y, H, nu)
    saved = self.idx
    self.idx = lambda j: np.array([s for s in saved(j) if s not in excl], dtype=np.int64)
    try:
        return _orig_pred(self, y, H, nu)
    finally:
        del self.idx


State._predecessors = _pred_excl


def finish(T, d, start):
    T.excl = {T.n - 2, T.n - 1}
    for s in range(start, len(d['orders'])):
        H = int(d['orders'][s])
        if T.add_stage(int(d['nodes'][s]), H, np.array(d['NU'][s][:H + 1], dtype=np.int64), extend=False) is None:
            return None
    T.excl = None
    return T


def analyze_pair(T, s1, s2):
    K = T.k
    Kk, n, c, h, levels = pairs.level_data_arrays(K, T.A, T.c, T.eta)
    out = []
    for L in levels:
        e1, e2 = L['ev'][s1], L['ev'][s2]
        same = s1 in L['blk_of'] and s2 in L['blk_of'] and L['blk_of'][s1] == L['blk_of'][s2]
        if same and e1 == 'r+' and e2 == 'r+':
            B = L['blocks'][L['blk_of'][s1]]
            out.append((L['k'], B['rk'].get(c[s1], 0), B['q'], B['kappa'], B['e'], B['rank']))
    newl1 = [L['k'] for L in levels if L['ev'][s1].endswith('+')]
    newl2 = [L['k'] for L in levels if L['ev'][s2].endswith('+')]
    return out, (h[s1], h[s2]), (newl1, newl2)


def main():
    path, seed = sys.argv[1], int(sys.argv[2])
    rest = [x for x in sys.argv[3:] if not x.startswith('--')]
    use_earlier = '--earlier' in sys.argv
    use_special = '--special' in sys.argv
    d = json.load(open(path))
    K = int(d['k'])
    n = len(d['orders'])
    amin = int(rest[0]) if rest else 1
    amax = int(rest[1]) if len(rest) > 1 else n - 1
    rng = np.random.default_rng(seed)
    S = State(K, rng)
    best = 0
    for a in range(1, amax + 1):
        # S holds stages 0..a-1; add stage a afterwards
        if a >= amin:
            ys = [int(rng.integers(2, P))]
            if use_earlier:
                ys += list(dict.fromkeys(S.c[1:]))[-6:]
            for H in range(K - 1, 1, -1):
                yl = list(ys)
                if use_special:
                    try:
                        yl += [int(y) for y in S.special_nodes(2, H)]
                    except Exception:
                        pass
                for y in yl:
                    T = S.chain(y, 2, H)
                    if T is None:
                        continue
                    s1, s2 = T.n - 2, T.n - 1
                    T = finish(T, d, a)
                    if T is None:
                        print(f"a={a} H={H}: finishing failed", flush=True)
                        continue
                    try:
                        res, hh, nl = analyze_pair(T, s1, s2)
                    except RuntimeError as ex:
                        print(f"a={a} H={H} y={'old' if y in S.c else 'new'}: analysis error {ex}", flush=True)
                        raise
                    nexc = sum(1 for r in res if r[1] and r[2] - r[3] - r[4] > 0)
                    best = max(best, nexc)
                    interior = [r for r in res if r[0] <= K - 4]
                    print(f"a={a} H={H} node={'earlier' if y in S.c else 'fresh/special'} orders={hh} "
                          f"new levels {nl[0][:1]}..{nl[0][-1:]} / {nl[1][:1]}..{nl[1][-1:]}: "
                          f"same-block rho levels (k, rank_y, q, kappa, e, rank) {res}; excess levels {nexc}; "
                          f"interior(k<=K-4) {len(interior)}", flush=True)
        H = int(d['orders'][a])
        if S.add_stage(int(d['nodes'][a]), H, np.array(d['NU'][a][:H + 1], dtype=np.int64), extend=False) is None:
            raise RuntimeError("replay failed")
    print("largest number of excess levels for one inserted pair:", best)


if __name__ == '__main__':
    main()
