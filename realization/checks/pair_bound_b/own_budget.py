"""own_budget.py (check B of realization/pair_bound/NOTES.md, Section 4): own implementation of the count with an excess budget.

Written from the rules as stated (block_count/bounds_big.py docstring, checks/block_count_b/own_bounds.py docstring), not
from the author's budget_dp.py.  Tables: check B of block_count's own tables (checks/block_count_b/tables/T_stored_80.txt =
N_gen, T_bud0_80.txt = N_0), which agree with the author's tables at all 3,003 pairs g, h >= 2, g + h <= 80.

Rules: increments g_k = d_(k+1) - d_k >= 2, d_5 = 5 (D5) or 7 (D7); the pair (g, h) = (g_k, g_(k+1)) at level k needs
k <= N_gen(g,h) and k + 1 <= (g+h)^2 + 3(g+h) + 1; not (2,2) for k >= 8, not (2,3) for k >= 13; floors d_9 >= 14,
d_10 >= 17; pairs outside the table: only Theorem 1 and growth >= 2.  Excess at level k: E = max(0, k - N_0(g,h))
(0 outside the table), with E <= Rlev and the sum over levels <= Btot.  The formula "allowed iff k <= min(N_gen, N_0 + E)"
is the author's assumption N_R = min(N_gen, N_0 + R); this program only needs N_R <= min(N_gen, N_0 + R) for validity.
S_lb(p) = q+1 + D5(q) + D5(q-1) (p = 2q), q+1 + D5(q) + min(1 + D5(q), D7(q)) (p = 2q+1).

State: (last increment g, budget used b) -> set of d (degrees <= 10, where floors act), then Pareto: least d with budget
<= b.  Exact.

usage: python3 -B own_budget.py control PMAX
       python3 -B own_budget.py table "p1 p2 ..." "pi1 ..." "L1 ..."
       python3 -B own_budget.py general "p1 p2 ..." "L1 ..."
       python3 -B own_budget.py nr_needed QMAX      (largest E actually usable at levels k <= QMAX, and where)
"""
import sys
import json
import numpy as np

INF = 10 ** 9
TB = '../block_count_b/tables'


def load(path):
    T = {}
    for line in open(path):
        g, h, n = map(int, line.split())
        T[g, h] = n
    return T


def mats(GMAX, tabdir=TB):
    Ts, T0 = load(f'{tabdir}/T_stored_80.txt'), load(f'{tabdir}/T_bud0_80.txt')
    Ng = np.full((GMAX + 1, GMAX + 1), INF, dtype=np.int64)
    N0 = np.full((GMAX + 1, GMAX + 1), INF, dtype=np.int64)
    for (g, h), v in Ts.items():
        if g <= GMAX and h <= GMAX:
            Ng[g, h] = v
            N0[g, h] = T0[g, h]
    return Ng, N0


def allowed_cost(Ng, N0, k):
    """boolean matrix of allowed (g, h) at level k (without budget) and the cost matrix E"""
    G = Ng.shape[0]
    a = np.arange(G)
    s = a[:, None] + a[None, :]
    ok = (a[:, None] >= 2) & (a[None, :] >= 2) & (k <= Ng) & (k + 1 <= s * s + 3 * s + 1)
    if k >= 8:
        ok[2, 2] = False
    if k >= 13:
        ok[2, 3] = False
    E = np.where(N0 >= INF, 0, np.maximum(0, k - N0))
    return ok, E


def least_d(Ng, N0, start, KMAX, Rlev, Btot):
    """D[K] = least d_K for K = 5..KMAX with the budgets."""
    G = Ng.shape[0]
    floors = {9: 14, 10: 17}
    D = {5: start}
    # states at degree m: dict (g_(m-1), b) -> set of d_m
    st = {}
    for g in range(2, G):
        st.setdefault((g, 0), set()).add(start + g)
    m = 6
    D[6] = min(min(v) for v in st.values())
    while m < 10 and m < KMAX:
        k = m - 1                     # pair (g_(m-1), g_m) at level m-1 gives d_(m+1)
        ok, E = allowed_cost(Ng, N0, k)
        new = {}
        for (g, b), ds in st.items():
            for h in range(2, G):
                if not ok[g, h]:
                    continue
                e = int(E[g, h])
                if e > Rlev or b + e > Btot:
                    continue
                for d in ds:
                    if d + h >= floors.get(m + 1, 0):
                        new.setdefault((h, b + e), set()).add(d + h)
        st = new
        m += 1
        D[m] = min(min(v) for v in st.values())
    # Pareto arrays: best[g, b] = least d_m with budget used <= b
    best = np.full((G, Btot + 1), INF, dtype=np.int64)
    for (g, b), ds in st.items():
        best[g, b] = min(best[g, b], min(ds))
    best = np.minimum.accumulate(best, axis=1)
    while m < KMAX:
        k = m - 1
        ok, E = allowed_cost(Ng, N0, k)
        nb = np.full_like(best, INF)
        gs, hs = np.nonzero(ok & (E <= Rlev))
        for g, h in zip(gs, hs):
            e = int(E[g, h])
            if e > Btot:
                continue
            src = best[g, :Btot + 1 - e]
            np.minimum(nb[h, e:], src + h, out=nb[h, e:])
        nb[nb >= INF // 2] = INF
        best = np.minimum.accumulate(nb, axis=1)
        m += 1
        D[m] = int(best[:, Btot].min())
    return D


def S_lb(p, Ng, N0, Rlev, Btot, cache):
    q = p // 2
    # exact reduction: if the total budget cannot bind (Btot >= Rlev * number of levels), the rule is per level only:
    # allowed iff k <= min(N_gen, N_0 + Rlev), i.e. Rlev = Btot = 0 with N_0 replaced by min(N_gen, N_0 + Rlev)
    if Rlev >= INF or Btot >= Rlev * q:
        Rl = min(Rlev, 10 ** 6)
        key = (q, 'perlevel', Rl)
        if key not in cache:
            N0p = np.where(N0 >= INF, INF, np.minimum(Ng, N0 + Rl))
            cache[key] = (least_d(Ng, N0p, 5, q, 0, 0), least_d(Ng, N0p, 7, q, 0, 0))
        D5, D7 = cache[key]
        return q + 1 + D5[q] + (D5[q - 1] if p % 2 == 0 else min(1 + D5[q], D7[q]))
    key = (q, Rlev, Btot)
    if key not in cache:
        cache[key] = (least_d(Ng, N0, 5, q, Rlev, Btot), least_d(Ng, N0, 7, q, Rlev, Btot))
    D5, D7 = cache[key]
    return q + 1 + D5[q] + (D5[q - 1] if p % 2 == 0 else min(1 + D5[q], D7[q]))


def gmax(q):
    return 4 * int(q ** 0.5) + 20


def main():
    mode = sys.argv[1]
    if mode == 'control':
        PM = int(sys.argv[2])
        Ng, N0 = mats(gmax(PM // 2))
        rg = json.load(open('../../block_count/res/stored_S80_K2500.json'))['R']
        r0 = json.load(open('../../block_count/res/bud0_S80_K2500.json'))['R']
        r3 = json.load(open('../../block_count/res/bud3_S80_K2500.json'))['R']
        r10 = json.load(open('../../block_count/res/bud10_S80_K2500.json'))['R']
        cache = {}
        bad = 0
        for p in range(20, PM + 1):
            q = p // 2
            v = (S_lb(p, Ng, N0, INF, q * q, cache), S_lb(p, Ng, N0, 0, 0, cache),
                 S_lb(p, Ng, N0, 3, 3 * q, cache), S_lb(p, Ng, N0, 10, 10 * q, cache))
            ref = (rg[str(p)], r0[str(p)], r3[str(p)], r10[str(p)])
            if v != ref:
                bad += 1
                print('MISMATCH', p, v, ref)
            if p <= 40 or p % 10 == 0:
                print(p, 'general, bud0, bud3, bud10:', v, 'stored refs:', ref, flush=True)
        print(f'control p = 20..{PM}: mismatches {bad}')
    elif mode == 'control2':
        # the full budget DP (state (g, b)) with budgets that cannot bind must agree with the per-level results
        PM = int(sys.argv[2])
        Ng, N0 = mats(gmax(PM // 2))
        refs = {R: json.load(open(f'../../block_count/res/{n}_S80_K2500.json'))['R'] for R, n in
                ((None, 'stored'), (0, 'bud0'), (1, 'bud1'), (3, 'bud3'), (10, 'bud10'))}
        bad = 0
        for p in range(20, PM + 1):
            q = p // 2
            for R, ref in refs.items():
                Rl, Bt = (q, q * q) if R is None else (R, R * q)
                D5, D7 = least_d(Ng, N0, 5, q, Rl, Bt), least_d(Ng, N0, 7, q, Rl, Bt)
                v = q + 1 + D5[q] + (D5[q - 1] if p % 2 == 0 else min(1 + D5[q], D7[q]))
                if v != ref[str(p)]:
                    bad += 1
                    print('MISMATCH', p, R, v, ref[str(p)])
            print(p, 'done', flush=True)
        print(f'control2 p = 20..{PM}: mismatches {bad}')
    elif mode == 'table':
        ps = [int(x) for x in sys.argv[2].split()]
        pis = [int(x) for x in sys.argv[3].split()]
        Ls = [int(x) for x in sys.argv[4].split()]
        Ng, N0 = mats(gmax(max(ps) // 2))
        cache = {}
        print('p general distinct', ' '.join(f'pi{pi}:L{L}' for pi in pis for L in Ls), ' '.join(f'pi{pi}:perlevel' for pi in pis))
        for p in ps:
            q = p // 2
            row = [S_lb(p, Ng, N0, INF, q * q, cache), S_lb(p, Ng, N0, 0, 0, cache)]
            row += [S_lb(p, Ng, N0, pi, L * pi, cache) for pi in pis for L in Ls]
            row += [S_lb(p, Ng, N0, pi, pi * q, cache) for pi in pis]
            print(p, *row, flush=True)
    elif mode == 'general':
        ps = [int(x) for x in sys.argv[2].split()]
        Ls = [int(x) for x in sys.argv[3].split()]
        for p in ps:
            q = p // 2
            Ng, N0 = mats(gmax(q))
            cache = {}
            n0 = S_lb(p, Ng, N0, INF, q * q, cache)
            row = [n0]
            for L in Ls:
                f = lambda n: n >= S_lb(p, Ng, N0, n // 2, L * (n // 2), cache)
                lo, hi = n0, 2 * n0
                if not f(hi):
                    raise RuntimeError('hi too small')
                while lo < hi:
                    mid = (lo + hi) // 2
                    if f(mid):
                        hi = mid
                    else:
                        lo = mid + 1
                # monotonicity spot check around the answer
                if lo > n0 and f(lo - 1):
                    raise RuntimeError('predicate not monotone at lo-1')
                row.append(lo)
            print(p, *row, flush=True)
    elif mode == 'nr_needed':
        QM = int(sys.argv[2])
        Ng, N0 = mats(gmax(QM))
        worst = {}
        for k in range(5, QM):
            ok, E = allowed_cost(Ng, N0, k)
            M = ok & (E > 0) & (Ng < INF)
            for g, h in zip(*np.nonzero(M)):
                e = int(E[g, h])
                key = (g + h <= 40)
                if e > worst.get(key, (0,))[0]:
                    worst[key] = (e, k, int(g), int(h))
        print('levels k <', QM, ': largest usable E inside g+h<=40:', worst.get(True), ' outside (41..80):', worst.get(False))


if __name__ == '__main__':
    main()
