"""Gain before proof: stage lower bounds if the excess of exact blocks summed over ALL levels of one end were bounded
(pair_bound, step 2). Not a proof: the hypothesis H_L below is not proved.

Count of ../block_count (bounds_big.py, scenario budR) with the per-level table N_R(g,h) = min(N_gen(g,h), N_0(g,h) + R)
([X] for R = 1, 3, 10 at g + h <= 80 and R = 2, 5, 20 at g + h <= 40 in ../block_count/NOTES.md 3.1 and its check B;
used here for every R, which is the shortcut). N_gen = scenario "stored" (the proved general count), N_0 = scenario bud0
(Lemma D with distinct nodes), both read from ../block_count/res/*_S80_K2500.json (tables g + h <= 80).
At level k the transition (g_k, g_(k+1)) = (g, h) is allowed if k <= N_gen(g,h) and the other rules of bounds_big.dp hold
(special pairs (2,2), (2,3), Theorem 1, floors d_9 >= 14, d_10 >= 17); it uses E = max(0, k - N_0(g,h)) units of excess.
Budgets: per level E <= Rlev (Lemma D: Rlev = pi, the number of equal-node pairs); summed over the levels of one end
E_total <= Btot.
Hypothesis H_L [H, not proved]: every equal-node pair produces excess at no more than L levels of each end, so
Btot = L * pi. Under H_L with pi unrestricted (pi <= n/2), the bound n >= S_lb(p; Rlev = n/2, Btot = L n/2) is solved for
the least consistent n.

usage: python3 -B budget_dp.py MODE ...
  MODE table  PMAX "pi1 pi2 ..." "L1 L2 ..."   : S_lb(p) for methods with <= pi pairs under H_L, p = 20..PMAX
  MODE general PMAX "L1 L2 ..." ["p1 p2 ..."]   : least n consistent with H_L for all methods (columns: general, L...)
  MODE control PMAX                           : reproduces bud0, stored (general) and bud3 of ../block_count/res
"""
import sys
import json
import numpy as np
from pathlib import Path

HERE = Path(__file__).resolve().parent
RES = HERE.parent / 'block_count' / 'res'
INF = 10 ** 9


def load_tables():
    Tg = np.array(json.load(open(RES / 'stored_S80_K2500.json'))['T'], dtype=np.int64)
    T0 = np.array(json.load(open(RES / 'bud0_S80_K2500.json'))['T'], dtype=np.int64)
    return Tg, T0


def dp_budget(Tg, T0, start, KMAX, Rlev, Btot, GMAX=None, floors={9: 14, 10: 17}):
    """least d_K (K = 5..KMAX) over increment sequences g_5, g_6, ... >= 2 from d_5 = start, using at most Btot units of
    excess in total and at most Rlev at one level.  State: (last increment g, budget used b) -> least d."""
    if GMAX is None:
        GMAX = 4 * int(KMAX ** 0.5) + 20
    HT = Tg.shape[0] - 1
    Ng = np.full((GMAX + 1, GMAX + 1), INF, dtype=np.int64)
    N0 = np.full((GMAX + 1, GMAX + 1), INF, dtype=np.int64)
    m = min(HT, GMAX) + 1
    Ng[:m, :m] = Tg[:m, :m]
    N0[:m, :m] = T0[:m, :m]
    G = np.arange(GMAX + 1)
    S = G[:, None] + G[None, :]
    th = S * S + 3 * S + 1
    valid = np.zeros((GMAX + 1, GMAX + 1), bool)
    valid[2:, 2:] = True
    out = {5: start}
    # exact phase with sets of d values (floors at degrees 9, 10): dict (g, b) -> set of d
    cur = {}
    for g in range(2, GMAX + 1):
        if start + g >= floors.get(6, 0):
            cur.setdefault((g, 0), set()).add(start + g)
    out[6] = min(min(v) for v in cur.values())
    k = 5

    def cost(k, g, h):
        if g == 2 and ((h == 2 and k >= 8) or (h == 3 and k >= 13)):
            return None
        if k > Ng[g, h] or k + 1 > th[g, h]:
            return None
        e = max(0, k - int(N0[g, h]))
        if e > Rlev:
            return None
        return e

    while k + 2 <= 10 and k + 2 <= KMAX:
        new = {}
        for (g, b), D in cur.items():
            for h in range(2, GMAX + 1):
                e = cost(k, g, h)
                if e is None or b + e > Btot:
                    continue
                for d in D:
                    if d + h >= floors.get(k + 2, 0):
                        new.setdefault((h, b + e), set()).add(d + h)
        cur = new
        out[k + 2] = min(min(v) for v in cur.values())
        k += 1
    # array phase: best[g, b] = least d
    best = np.full((GMAX + 1, Btot + 1), INF, dtype=np.int64)
    for (g, b), D in cur.items():
        best[g, b] = min(best[g, b], min(D))
    while k + 2 <= KMAX:
        mask = valid & (Ng >= k) & (th >= k + 1)
        if k >= 8:
            mask[2, 2] = False
        if k >= 13:
            mask[2, 3] = False
        E = np.maximum(0, k - N0)
        mask &= (E <= Rlev)
        nb = np.full_like(best, INF)
        # transitions g -> h with cost E[g,h]
        for e in np.unique(E[mask]):
            Me = mask & (E == e)
            if not Me.any():
                continue
            e = int(e)
            if e > Btot:
                continue
            # for each b: cand[h, b+e] = min_g best[g, b] over Me[g, h]
            src = best[:, :Btot + 1 - e]                       # (G, B')
            # min over g of where(Me[g,h], src[g,b], INF): do per h
            for h in np.nonzero(Me.any(axis=0))[0]:
                gs = np.nonzero(Me[:, h])[0]
                v = src[gs, :].min(axis=0)
                tgt = nb[h, e:]
                np.minimum(tgt, v, out=tgt)
        upd = nb < INF
        nb[upd] += G[:, None].repeat(nb.shape[1], axis=1)[upd]
        # least d with budget used <= b (monotone in b)
        best = np.minimum.accumulate(nb, axis=1)
        out[k + 2] = int(best[:, Btot].min())
        k += 1
    return out


def stage_bound(p, Tg, T0, Rlev, Btot, cache):
    q = p // 2
    key = (q, Rlev, Btot)
    if key not in cache:
        cache[key] = (dp_budget(Tg, T0, 5, q, Rlev, Btot), dp_budget(Tg, T0, 7, q, Rlev, Btot))
    D5, D7 = cache[key]
    a = q + 1 + D5[q]
    return a + D5[q - 1] if p % 2 == 0 else a + min(1 + D5[q], D7[q])


def main():
    mode = sys.argv[1]
    Tg, T0 = load_tables()
    if mode == 'control':
        # Btot = Rlev = 0 must reproduce bud0 (distinct nodes), Rlev = Btot = large must reproduce the general count
        PM = int(sys.argv[2])
        r0 = json.load(open(RES / 'bud0_S80_K2500.json'))['R']
        rg = json.load(open(RES / 'stored_S80_K2500.json'))['R']
        r3 = json.load(open(RES / 'bud3_S80_K2500.json'))['R']
        q = PM // 2
        D = {}
        for name, Rl, Bt in (('bud0', 0, 0), ('general', 10 ** 6, q * q), ('bud3 (per level 3, no total)', 3, 3 * q)):
            D5 = dp_budget(Tg, T0, 5, q, Rl, Bt)
            D7 = dp_budget(Tg, T0, 7, q, Rl, Bt)
            D[name] = (D5, D7)
        bad = 0
        for p in range(20, PM + 1):
            qq = p // 2
            vals = {}
            for name, (D5, D7) in D.items():
                # recompute with KMAX = q of this p: the DP values at degree qq do not depend on KMAX
                a = qq + 1 + D5[qq]
                vals[name] = a + D5[qq - 1] if p % 2 == 0 else a + min(1 + D5[qq], D7[qq])
            ref = {'bud0': r0[str(p)], 'general': rg[str(p)], 'bud3 (per level 3, no total)': r3[str(p)]}
            for nm in vals:
                if vals[nm] != ref[nm]:
                    bad += 1
                    print('MISMATCH', p, nm, vals[nm], ref[nm])
        print(f'control p = 20..{PM}: mismatches {bad}')
        return
    if mode == 'table':
        PM = int(sys.argv[2])
        pis = [int(x) for x in sys.argv[3].split()]
        Ls = [int(x) for x in sys.argv[4].split()]
        cache = {}
        ps = [p for p in range(20, PM + 1)]
        print('p general distinct ' + ' '.join(f'pi{pi}_L{L}' for pi in pis for L in Ls) + ' ' +
              ' '.join(f'pi{pi}_perlevel' for pi in pis))
        for p in ps:
            row = [stage_bound(p, Tg, T0, 10 ** 6, (p // 2) ** 2, cache), stage_bound(p, Tg, T0, 0, 0, cache)]
            for pi in pis:
                for L in Ls:
                    row.append(stage_bound(p, Tg, T0, pi, L * pi, cache))
            for pi in pis:
                row.append(stage_bound(p, Tg, T0, pi, pi * (p // 2), cache))
            print(p, *row, flush=True)
        return
    if mode == 'general':
        PM = int(sys.argv[2])
        Ls = [int(x) for x in sys.argv[3].split()]
        cache = {}
        for p in [int(x) for x in sys.argv[4].split()] if len(sys.argv) > 4 else range(20, PM + 1):
            row = []
            n0 = stage_bound(p, Tg, T0, 10 ** 6, (p // 2) ** 2, cache)   # general count: a valid lower bound
            row.append(n0)
            for L in Ls:
                # least n >= n0 with n >= lb(n), lb(n) = bound with pi = n // 2 pairs under H_L; the predicate is upward
                # closed in n (lb is nonincreasing in n), so bisection is exact
                lo, hi = n0, 4 * n0
                if hi < stage_bound(p, Tg, T0, hi // 2, L * (hi // 2), cache):
                    raise RuntimeError('upper end too small')
                while lo < hi:
                    mid = (lo + hi) // 2
                    if mid >= stage_bound(p, Tg, T0, mid // 2, L * (mid // 2), cache):
                        hi = mid
                    else:
                        lo = mid + 1
                row.append(lo)
            print(p, *row, flush=True)
        return


if __name__ == '__main__':
    main()
