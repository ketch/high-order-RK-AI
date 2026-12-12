"""Profile construction (pair_bound, step 3): one chain pair rho-new in one exact block at w+1 consecutive levels.

Recipe (dimension count in NOTES.md, Section 3): with u_i = dim U_i(a) at the insertion point a,
  (a) greedy "highest order first" (construct.greedy_step) until the levels < j are dead and u_j = 2;
  (b) for i = 1..w+2: single-level stages of order j+i whose functional kills U_(j+i-1) (env chain_space with Lc = H,
      fresh random node, order not extended), until u_(j+i) = u_(j+i-1) + 2 for i <= w+1 (kappa_(j+i-1) = 1) and
      u_(j+w+2) = u_(j+w+1) + 1;
  (c) a chain pair at a fresh node: functionals psi o J and psi, orders H = j+w+2 and H+1 (env chain, m = 2);
  (d) completion by the greedy (admissible at K), then the block analysis of pairs.py on the whole system.
Reported: the levels at which the pair is rho-new in one exact block, rank(sigma|G_y), q, kappa, e, excess.

usage: python3 -B profile.py K j w SEED [TRIES=20]
"""
import sys
import numpy as np
from env import State, P
import construct as C
import pairs


def single(S, H, rng, tries=5):
    """a stage of order exactly H at a fresh node, functional killing U_(H-1) (new only at level H)."""
    for _ in range(tries):
        y = int(rng.integers(2, P))
        V = S.chain_space(y, 1, H, Lc=H)
        if V.shape[0] == 0:
            return None
        nu = S.randvec(V)
        if not S.useful(nu, H):
            continue
        T = S.copy()
        if T.add_stage(y, H, nu, extend=False) is None:
            raise RuntimeError("Lemma A failed for a single-level stage")
        return T
    return None


def u(S):
    return [S.U(i).shape[0] for i in range(S.k + 1)]


def build(K, j, w, rng):
    S = State(K, rng)
    while True:
        uu = u(S)
        if all(x == 0 for x in uu[1:j]) and uu[j] == 2:
            break
        if all(x == 0 for x in uu[1:j]) and uu[j] < 2:
            return None, "u_j dropped below 2"
        S = C.greedy_step(S, rng)
    for i in range(1, w + 3):
        target = u(S)[j + i - 1] + (2 if i <= w + 1 else 1)
        while u(S)[j + i] > target:
            T = single(S, j + i, rng)
            if T is None:
                return None, f"no single-level stage of order {j + i} (u = {u(S)})"
            S = T
        if u(S)[j + i] < target:
            return None, f"u_{j + i} below target"
    return S, "ok"


def main():
    K, j, w, seed = (int(x) for x in sys.argv[1:5])
    tries = int(sys.argv[5]) if len(sys.argv) > 5 else 20
    rng = np.random.default_rng(seed)
    best = 0
    for t in range(tries):
        S, msg = build(K, j, w, rng)
        if S is None:
            print(f"try {t}: prefix failed: {msg}", flush=True)
            continue
        H = j + w + 2
        ua = u(S)
        T = None
        for _ in range(5):
            T = S.chain(int(rng.integers(2, P)), 2, H)
            if T is not None:
                break
        if T is None:
            print(f"try {t}: chain pair of order {H} infeasible; u-profile {ua}", flush=True)
            continue
        s1, s2 = T.n - 2, T.n - 1
        c1 = C.cut_levels(S, T, s1, K)
        c2 = C.cut_levels(S, T, s2, K)
        Tc = C.complete(T, rng)
        Kk, n, c, h, levels = pairs.level_data_arrays(K, Tc.A, Tc.c, Tc.eta)
        res = []
        for L in levels:
            e1, e2 = L['ev'][s1], L['ev'][s2]
            same = s1 in L['blk_of'] and s2 in L['blk_of'] and L['blk_of'][s1] == L['blk_of'][s2]
            if same and e1 == 'r+' and e2 == 'r+':
                B = L['blocks'][L['blk_of'][s1]]
                res.append((L['k'], B['rk'].get(c[s1], 0), B['q'], B['kappa'], B['e'], B['q'] - B['kappa'] - B['e']))
        nexc = sum(1 for r in res if r[1] > 0 and r[5] > 0)
        best = max(best, nexc)
        print(f"try {t}: prefix {S.n} stages, u-profile {ua}; pair orders {T.h[s1]},{T.h[s2]}, new at {c1} / {c2}; "
              f"completed n = {Tc.n}; same-block rho levels (k, rank_y, q, kappa, e, excess): {res}; "
              f"levels with excess {nexc}", flush=True)
    print(f"K = {K}, j = {j}, w = {w}: largest number of excess levels for the pair: {best}")


if __name__ == '__main__':
    main()
