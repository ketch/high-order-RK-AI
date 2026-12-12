"""Check A of block_count, Section 3.2: the hand bound N(g,h) <= g^2 + gh + 3g + 2h + 1 and the grouping argument.

(a) DP over event sequences of the simplified model that the hand argument uses (and nothing else):
    new alpha: kappa += 1, new stage; old alpha: separator; beta: new (separator, new stage), down (kappa -= 1,
    separator), or nothing (separator); rho: new (in the current exact block; at most kappa + e new rho per block),
    down (kappa -= 1, separator). kappa >= 0 throughout. Two variants: e = 1 always (the hand argument), and
    e = [X != 0] with X switched on at the first old alpha or down stage.
    The maximum must be <= B(g,h) = g^2 + gh + 3g + 2h + 1.
(b) Explicit constants of 3.2(b): for all g, h <= GM and every k with k <= B(g,h):
    g >= h  =>  g > sqrt(k/2) - 5/4;   g < h  =>  g + h > sqrt(2k) - 5/2.
(c) Relaxed minimization: dmin(K) = min sum_{k=1}^{K-1} g_k over integer g_k >= 0 with k - pi <= B(g_k, g_(k+1))
    for 1 <= k <= K-1 (g_K free). Compared with the explicit lower bound of CHECK.md, Section 3:
    dmin(K) >= sum_{k=k0}^{K-1} sqrt((k - pi)/2) - 1.62 (K - k0) - sqrt(K/2),  k0 = pi + 1;
    and fitted to a K^(3/2) + b K + c (expect a = sqrt(2)/3 = 0.4714 for pi = 0).
"""
import sys
import math
from functools import lru_cache
import numpy as np

sys.setrecursionlimit(100000)


def B(g, h):
    return g * g + g * h + 3 * g + 2 * h + 1


def dp_max(g, h, use_X):
    @lru_cache(maxsize=None)
    def best(fr, bl, kap, run, X):
        e = X if use_X else 1
        r = 0
        if fr:
            r = max(r, 1 + best(fr - 1, bl, kap + 1, 0, X))          # new alpha
            r = max(r, best(fr - 1, bl, kap, 0, 1))                  # old alpha
        if bl:
            r = max(r, 1 + best(fr, bl - 1, kap, 0, X))              # new beta
            if kap:
                r = max(r, best(fr, bl - 1, kap - 1, 0, 1))          # down beta
            r = max(r, best(fr, bl - 1, kap, 0, X))                  # beta without effect
        if run + 1 <= kap + e:
            r = max(r, 1 + best(fr, bl, kap, run + 1, X))            # new rho
        if kap:
            r = max(r, best(fr, bl, kap - 1, 0, 1))                  # down rho
        return r
    v = best(g, h, 0, 0, 0)
    best.cache_clear()
    return v


def part_a(GH):
    worst = None
    for g in range(1, GH):
        for h in range(1, GH - g + 1):
            v1 = dp_max(g, h, False)
            v2 = dp_max(g, h, True)
            if v1 > B(g, h) or v2 > v1:
                raise RuntimeError(f"hand bound fails at {(g, h)}: {v1}, {v2}, B = {B(g, h)}")
            gap = B(g, h) - v1
            if worst is None or gap < worst[0]:
                worst = (gap, g, h, v1, v2)
    print(f"(a) g + h <= {GH}: DP(e=1) <= B everywhere, DP(e=[X]) <= DP(e=1); smallest B - DP(e=1) = {worst[0]} at "
          f"(g,h) = {worst[1:3]} (DP values {worst[3]}, {worst[4]})")
    for (g, h) in [(2, 2), (3, 3), (5, 5), (8, 8), (10, 4), (4, 10)]:
        print(f"    (g,h) = {(g, h)}: DP(e=1) = {dp_max(g, h, False)}, DP(e=[X]) = {dp_max(g, h, True)}, B = {B(g, h)}")


def part_b(GM):
    for g in range(0, GM + 1):
        for h in range(0, GM + 1):
            kmax = B(g, h)
            if g >= h:
                if not g > math.sqrt(kmax / 2) - 1.25:
                    raise RuntimeError(f"down bound fails at {(g, h)}")
            else:
                if not g + h > math.sqrt(2 * kmax) - 2.5:
                    raise RuntimeError(f"up bound fails at {(g, h)}")
    print(f"(b) explicit constants hold for all 0 <= g, h <= {GM} (checked at k = B(g,h), the worst k)")


def dmin(K, pi, GM):
    gs = np.arange(GM + 1)
    Bm = (gs[:, None] ** 2 + gs[:, None] * gs[None, :] + 3 * gs[:, None] + 2 * gs[None, :] + 1)   # B(g, g')
    INF = 10 ** 15
    D = np.zeros(GM + 1, dtype=np.int64)      # D_1(g) = 0 (empty sum)
    out = {}
    for k in range(1, K):
        ok = Bm >= k - pi                          # constraint at level k on (g_k, g_(k+1))
        cand = np.where(ok, (D + gs)[:, None], INF)
        D = cand.min(axis=0)
        out[k + 1] = int(D.min())
    if out[K] >= INF:
        raise RuntimeError("GM too small")
    return out


def explicit_lb(K, pi):
    k0 = pi + 1
    s = sum(math.sqrt((k - pi) / 2) for k in range(k0, K))
    return s - 1.62 * max(K - k0, 0) - math.sqrt(K / 2)


def part_c(KMAX, GM):
    for pi in (0, 3, 10, 50):
        dm = dmin(KMAX, pi, GM)
        bad = [K for K in range(2, KMAX + 1) if dm[K] < explicit_lb(K, pi) - 1e-9]
        if bad:
            raise RuntimeError(f"explicit lower bound fails, pi = {pi}, K = {bad[:5]}")
        Ks = np.arange(KMAX // 4, KMAX + 1)
        y = np.array([dm[K] for K in Ks], dtype=float)
        M = np.vstack([Ks ** 1.5, Ks, np.ones_like(Ks, dtype=float)]).T
        a, b, c = np.linalg.lstsq(M, y, rcond=None)[0]
        print(f"(c) pi = {pi}: dmin(K) >= explicit bound for all 2 <= K <= {KMAX}; fit over [{KMAX // 4}, {KMAX}]: "
              f"a = {a:.4f} (sqrt2/3 = {math.sqrt(2) / 3:.4f}), b = {b:.3f}; dmin({KMAX}) = {dm[KMAX]}, "
              f"explicit = {explicit_lb(KMAX, pi):.1f}, sum sqrt(k/2) = {sum(math.sqrt(k / 2) for k in range(1, KMAX)):.1f}")


if __name__ == '__main__':
    part_a(int(sys.argv[1]) if len(sys.argv) > 1 else 24)
    part_b(400)
    part_c(int(sys.argv[2]) if len(sys.argv) > 2 else 2500, 260)
