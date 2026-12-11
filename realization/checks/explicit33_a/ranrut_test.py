"""Control for the random tree sampler of chk33.py: RANRUT must be uniform over the rooted trees of order n.
Draws K*t_n trees for n = 6, 8, 10 and compares the counts with the uniform distribution (chi-square statistic,
which has mean t_n - 1 and standard deviation sqrt(2 (t_n - 1)) under uniformity)."""
import random, math, sys
sys.argv = sys.argv[:1]
import chk33 as C

rng = random.Random(12345)
for n, K in ((6, 2000), (8, 200), (10, 100)):
    T = C.all_trees(n)[n]
    idx = {t: k for k, t in enumerate(T)}
    cnt = [0] * len(T)
    N = K * len(T)
    for _ in range(N):
        t = C.ranrut(n, rng)
        assert C.order(t) == n and t in idx, 'sampled tree not in the enumeration'
        cnt[idx[t]] += 1
    e = N / len(T)
    chi2 = sum((x - e) ** 2 / e for x in cnt)
    df = len(T) - 1
    z = (chi2 - df) / math.sqrt(2 * df)
    print('n = %2d: %d trees, %d draws, all drawn trees valid; every tree drawn: %s; chi2 = %.1f (df %d, z = %+.2f)'
          % (n, len(T), N, min(cnt) > 0, chi2, df, z))
