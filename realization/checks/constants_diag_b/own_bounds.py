"""own_bounds.py (check B of constants_diag): stage lower bounds S_lb(p) from a table N(g,h), with the combination of
growth13/bounds13.py (read from that file and growth10/count10.py, re-implemented here):
  increments g_k = d_(k+1) - d_k >= 2 (no upper limit other than GMAX, see below); d_5 = 5 (columns) or 7 (rows, odd p);
  a pair (g, h) = (g_k, g_(k+1)) needs  k <= N(g,h)  (min(k, p-k) = k here since k <= q-2)  and  k+1 <= (g+h)^2 + 3(g+h) + 1 (Thm 1);
  special rules: not (2,2) for k >= 8, not (2,3) for k >= 13;  floors d_9 >= 14, d_10 >= 17 (p >= 20);
  S_lb(p) = q+1 + D5(q) + D5(q-1) for p = 2q;  q+1 + D5(q) + min(1 + D5(q), D7(q)) for p = 2q+1.
Pairs outside the table are allowed (only Thm 1 and growth >= 2 apply).  The minimization is exact: all values of d are kept up to
degree 10 (where the floors act), then the least d for each last increment (the remaining constraints depend only on k and it).
'thm1only': no table, no special rules, no floors (control: Theorem 1 of superlinear/PROOF.md alone).
usage: python3 own_bounds.py TABLE|thm1only KMAX GMAX OUT.json [TABLE_MAX_SUM|- [strict]]"""
import sys, json, time
import numpy as np
INF = 10**9

def load_table(path, smax=None):
    T = {}
    for l in open(path):
        g, h, n = map(int, l.split())
        if smax is None or g + h <= smax: T[g, h] = n
    return T

def dp(T, start, KMAX, GMAX, special=True, floors=None, strict=False):
    """D[K] = least d_K, K = 5..KMAX; also returns the least increment path to D[KMAX].
    strict: pairs outside the table are forbidden (an upper bound for the value with any larger table; if it equals the value with
    outside pairs allowed, which is a lower bound for any larger table, the table range does not matter)."""
    floors = floors or {}
    G = np.arange(GMAX + 1)
    Nm = np.full((GMAX + 1, GMAX + 1), INF, dtype=np.int64)
    for (g, h), n in T.items():
        if g <= GMAX and h <= GMAX: Nm[g, h] = n
    S = G[:, None] + G[None, :]
    thm1 = S**2 + 3*S + 1
    valid = (G[:, None] >= 2) & (G[None, :] >= 2)
    if strict: valid = valid & (Nm < INF)
    def okmat(k):
        M = valid & (k <= Nm) & (k + 1 <= thm1)
        if special:
            if k >= 8: M[2, 2] = False
            if k >= 13: M[2, 3] = False
        return M
    D = {5: start}
    # exact phase: sets of (last g, d) up to degree 10, with history
    cur = {(g, start + g): ((g,)) for g in range(2, GMAX + 1) if start + g >= floors.get(6, 0)}
    D[6] = min(d for g, d in cur)
    m = 6                                   # cur holds states at degree m: (g_(m-1), d_m)
    while m < 10 and m < KMAX:
        k = m - 1; M = okmat(k); new = {}
        for (g, d), hist in cur.items():
            for h in range(2, GMAX + 1):
                if M[g, h] and d + h >= floors.get(m + 1, 0):
                    key = (h, d + h)
                    if key not in new: new[key] = hist + (h,)
        cur = new; m += 1; D[m] = min(d for g, d in cur)
    # reduced phase: least d per last increment
    best = np.full(GMAX + 1, INF, dtype=np.int64); hist = {}
    for (g, d), hh in cur.items():
        if d < best[g]: best[g] = d; hist[g] = hh
    back = []                               # back[i][h] = previous g of the best state
    while m < KMAX:
        k = m - 1; M = okmat(k)
        cand = np.where(M, best[:, None], INF)
        arg = cand.argmin(axis=0); val = cand[arg, np.arange(GMAX + 1)]
        nb = np.where(val < INF, val + G, INF)
        if m + 1 in floors: nb = np.where(nb >= floors[m + 1], nb, INF)
        back.append(arg); best = nb; m += 1; D[m] = int(best.min())
    # path to D[KMAX]
    h = int(best.argmin()); path = [h]
    for arg in reversed(back): h = int(arg[h]); path.append(h)
    path = list(hist[path[-1]][:-1]) + path[::-1]
    return D, path

def stage_bounds(D5, D7, PMAX):
    R = {}
    for p in range(20, PMAX + 1):
        q = p // 2
        R[p] = q + 1 + D5[q] + (D5[q - 1] if p % 2 == 0 else min(1 + D5[q], D7[q]))
    return R

if __name__ == '__main__':
    src, KMAX, GMAX, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    smax = int(sys.argv[5]) if len(sys.argv) > 5 and sys.argv[5] != '-' else None
    strict = len(sys.argv) > 6 and sys.argv[6] == 'strict'
    t0 = time.time()
    if src == 'thm1only':
        T, sp, fl = {}, False, {}
    else:
        T, sp, fl = load_table(src, smax), True, {9: 14, 10: 17}
    D5, path5 = dp(T, 5, KMAX, GMAX, sp, fl, strict)
    D7, _ = dp(T, 7, KMAX, GMAX, sp, fl, strict)
    R = stage_bounds(D5, D7, 2*KMAX)
    pairs = list(zip(path5[:-1], path5[1:]))
    outside = [(5 + i, a, b) for i, (a, b) in enumerate(pairs) if (a, b) not in T]
    tsum = max([g + h for g, h in T] or [0])
    json.dump(dict(src=src, KMAX=KMAX, GMAX=GMAX, tablemax=tsum, D5=D5, D7=D7, R=R, path5=path5,
                   pairs_outside_table=len(outside), last_outside=outside[-5:], maxinc=max(path5)), open(out, 'w'))
    print(src, 'KMAX', KMAX, 'GMAX', GMAX, 'table g+h max', tsum, 'time %.1fs' % (time.time() - t0),
          'max increment on path', max(path5), 'pairs on the path outside the table:', len(outside), outside[-3:])
    for p in (60, 80, 100, 200, 300, 500, 1000, 1500, 2000):
        if p in R: print('  p', p, 'S_lb', R[p])
