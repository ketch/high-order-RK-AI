"""analyze.py RES1.json [RES2.json ...]: fits and structure for the outputs of bounds_big.py.
For each scenario: S_lb(p) at p = 100, 200, 500, 1000, 2000, 5000; least-squares fits S_lb(p) = a p^(3/2) + b p + c on several ranges
of p (all p, even and odd), and with an extra p^(1/2) term; the same for d_K (from d_5 = 5): d_K = al K^(3/2) + be K + ga, with
a = al / sqrt(2) the implied leading constant; the optimal path: are all its pairs inside the count table, which constraint binds;
'local rate': least (a+b)/2 over 2-periodic increments (a, b, a, b, ...) allowed at degree k, compared with Theorem 1 alone."""
import sys, json
import numpy as np
INF = 10**9
def fit(x, y, cols):
    M = np.column_stack([c(x) for c in cols]); return np.linalg.lstsq(M, y, rcond=None)[0]
C3 = [lambda x: x**1.5, lambda x: x, lambda x: np.ones_like(x)]
C4 = [lambda x: x**1.5, lambda x: x, lambda x: x**0.5, lambda x: np.ones_like(x)]
def local_rate(T, k, S):
    """least (a+b)/2 over pairs with (a,b) and (b,a) both allowed at k (count N >= k and Theorem 1), and the least with Theorem 1 only"""
    def ok(g, h, cnt=True):
        th = (g + h)**2 + 3*(g + h) + 1 >= k + 1
        if not cnt: return th
        n = T[g][h] if g < len(T) and h < len(T) and g + h <= S else INF
        if g == 2 and ((h == 2 and k >= 8) or (h == 3 and k >= 13)): return False
        return th and n >= k
    best = (INF, None); best1 = INF
    for a in range(2, 200):
        for b in range(a, 200):
            if a + b >= best[0]: break
            if ok(a, b) and ok(b, a): best = (a + b, (a, b))
    for s in range(4, 400):
        if ok(2, s - 2, False): best1 = s; break
    return best[0]/2, best[1], best1/2
def main():
    for fn in sys.argv[1:]:
        r = json.load(open(fn)); sc = r['scen']; S = r['HT']; T = r['T']
        R = {int(p): v for p, v in r['R'].items()}; D5 = {int(k): v for k, v in r['D5'].items()}
        P = np.array(sorted(R)); Y = np.array([R[p] for p in P], float); Pmax = P.max()
        print('=== %s  (table g + h <= %d, KMAX %d, GMAX %d)' % (sc, S, r['KMAX'], r['GMAX']))
        print('  S_lb(p):', ', '.join('%d: %d' % (p, R[p]) for p in (100, 200, 500, 1000, 2000, 3000, 4000, 5000) if p in R),
              '  S_lb/p^1.5 at 5000: %.4f' % (R[Pmax]/Pmax**1.5))
        for lo, hi in ((100, 1000), (200, 2000), (500, 2000), (1000, 3000), (1000, 5000), (2000, 5000), (100, 5000)):
            m = (P >= lo) & (P <= hi)
            if m.sum() < 10 or hi > Pmax: continue
            a3 = fit(P[m].astype(float), Y[m], C3); a4 = fit(P[m].astype(float), Y[m], C4)
            print('  fit p in [%4d,%4d]: a = %.4f (b = %.3f, c = %.1f);  with p^(1/2) term: a = %.4f' % (lo, hi, a3[0], a3[1], a3[2], a4[0]))
        K = np.array(sorted(k for k in D5 if k >= 50)); Dv = np.array([D5[k] for k in K], float)
        for lo, hi in ((100, 1000), (500, 2500), (1000, 2500)):
            m = (K >= lo) & (K <= hi)
            if m.sum() < 10: continue
            al = fit(K[m].astype(float), Dv[m], C3)
            print('  d_K fit K in [%d,%d]: d_K ~ %.4f K^1.5 + %.3f K;  implied a = al/sqrt(2) = %.4f' % (lo, hi, al[0], al[1], al[0]/2**0.5))
        pth = r['path5']; k0 = pth['k0']; path = pth['path']
        pairs = [(k0 + i, path[i], path[i + 1]) for i in range(len(path) - 1)]
        out = [(k, g, h) for k, g, h in pairs if g + h > S]
        print('  path to d_KMAX: pairs outside the count table:', len(out), out[:3])
        def why(k, g, h):
            n = T[g][h] if g + h <= S else INF; th = (g + h)**2 + 3*(g + h) + 1
            return 'N=%s thm1=%d' % ('inf' if n >= INF else n, th)
        for kk in (100, 500, 1000, 2000, 2400):
            i = kk - k0
            if 0 <= i < len(pairs): k, g, h = pairs[i]; print('   k=%d pair (%d,%d): %s; local rate %.1f %s, Theorem 1 alone %.1f, sqrt(k)/2 = %.1f' % ((k, g, h, why(k, g, h)) + local_rate(T, k, S) + (k**0.5/2,)))
if __name__ == '__main__':
    main()
