"""Negative tests modulo P. Each variant is one step outside the hypotheses; the control next to it is inside."""
import random
import numpy as np
import build as F, verify as V
from build import zeros, red, el, inv, Delta

print("1. One generation with K = 2q+1 (allowed) and K = 2q+2 (not allowed): dense order obtained, K+1 wanted")
for q in range(1, 8):
    out = []
    for K in (2 * q + 1, 2 * q + 2):
        rng = random.Random(q)
        N = F.Dcount(q) + Delta(q, K) + (q + 1) + (K - q)
        tab, B = F.dense(q, rng, True, N)
        B = F.generation(tab, B, q, K, rng, True)
        assert tab.n == N
        # k-row order: all rows B_d exact up to h^(K+1)
        out.append((K, K + 1, V.series_dense_order(tab.A, B, K + 3)))
    assert out[0][2] == out[0][1] and out[1][2] < out[1][1]
    print("  q", q, "(K, wanted, obtained)", out)

print("2. Inaccurate stages in m': the k-rows of the old method (front q-1) used as if they were good rows, without pool")
for n, K in ((3, 4), (4, 5), (5, 7), (6, 8), (7, 10)):
    rng = random.Random(n)
    f = n - 1
    N = F.Dcount(n) + Delta(f, K)
    tab, B = F.dense(n, rng, True, N)
    start = [(tab.unit(0), [el(1)] + [el(0)] * f)]
    for d in range(f + 1):
        start.append((B[d], [el(1) if i == d else el(0) for i in range(f + 1)]))
    tab.badv = set()
    before = tab.n
    B2, _, _ = F.pipeline(tab, f, K, rng, start, None, {int(x) for x in tab.c}, False)
    o = V.series_dense_order(tab.A, B2, K + 3)
    print("  old dense order", n, "wanted", K + 1, "obtained", o)

print("2b. One wrong ingredient only: in the pool of a correct generation one evaluation stage has order q-1 (valuation q)")
for q in (2, 3, 4, 5):
    for wrong in (False, True):
        K = 2 * q + 1
        rng = random.Random(q)
        N = F.Dcount(q) + Delta(q, K) + (q + 1) + (K - q)
        tab, B = F.dense(q, rng, True, N)
        add = tab.add
        cnt = [0]
        def patched(row, node, add=add, cnt=cnt, wrong=wrong, B=B, q=q, rng=rng):
            cnt[0] += 1
            if wrong and cnt[0] == 1:      # change the first pool stage by a multiple of B_(q-1) k = O(h^q), same node
                row = red(row + rnd_ * B[q - 1])
            return add(row, node)
        rnd_ = F.rnd(random.Random(77))
        tab.add = patched
        B2 = F.generation(tab, B, q, K, rng, True)
        print("  q", q, "wanted", K + 1, "wrong stage" if wrong else "control", "obtained", V.series_dense_order(tab.A, B2, K + 3))

print("2c. One stage of order j = n by Lemma A; g always from the old stages. Old stages have v >= q'+1, q' = ceil(n/2)-1:")
print("    so 2v >= n+1 fails for even n and holds for odd n, and m' from the old stages should fail exactly for even n")
for n in (4, 5, 6, 7):
    # new stage of order j = n with generic functional, m' from the accurate pool, g from the OLD stages (rows B, order n-1)
    for old_in_m in (False, True):
        rng = random.Random(n)
        N = F.Dcount(n) + n + 2
        tab, B = F.dense(n, rng, True, N)
        pts = [0]
        for _ in range(n):
            x = F.rnd(rng)
            co = np.array([red(F.red(pow(x, d + 1, F.P)) * inv(d + 1)) for d in range(n)])
            pts.append(tab.add(F.vecmat(co, B), x))
        nu = [F.rnd(rng) for _ in range(n + 1)]
        x = F.rnd(rng)
        g = F.vecmat(np.array([red(nu[d + 1] * inv(d + 1)) for d in range(n)]), B)
        want = [red(-(nu[d + 1] - x * nu[d])) for d in range(n)]     # m' of order n-1
        if old_in_m:
            mp = F.vecmat(np.array(want), B)
        else:
            Fm = zeros(n, n)
            for i, s in enumerate(pts[1:]):
                for d in range(n):
                    Fm[i, d] = pow(int(tab.c[s]), d, F.P)
            X = F.inverse_pick(Fm)
            mp = zeros(N)
            mp[pts[1:]] = F.vecmat(np.array(want), X)
        s, z, r = tab.lemmaA(nu, x, g, mp)
        S = V.Series(3, n + 3, 5); y = S.exact(); U, k = S.stages(tab.A[:tab.n, :tab.n])
        v = (r[:tab.n][:, None, None] * k % F.P).sum(0) % F.P
        ex = np.zeros_like(v)
        for d in range(n + 1):
            ex[:, d + 1] = y[:, d + 1] * (d + 1) % F.P * nu[d] % F.P
        w = V.first_wrong((v - ex) % F.P)
        print("  order", n, "m' from", "old stages" if old_in_m else "pool", ": r k = nu(y') holds mod h^%s," % w, "wanted at least mod h^%d" % (n + 2))

print("3. Endpoint with e = n (allowed) and e = n+1, n+2 (not allowed): order obtained, n+e+2 wanted")
for n in range(1, 9):
    out = []
    for e in (n, n + 1, n + 2):
        rng = random.Random(10 * n + e)
        N = F.Dcount(n) + n + 1 + Delta(0, e) + e
        tab, B = F.dense(n, rng, True, N)
        b = F.endpoint(tab, B, n, e, rng, True, allow_any_e=True)
        out.append((e, n + e + 2, V.series_order(tab.A, b, n + e + 4)))
    assert out[0][1] == out[0][2] and out[1][2] < out[1][1]
    print("  n", n, "(e, wanted, obtained)", out)

print("4. Sensitivity: two entries of one row of the second part changed, row sum kept, e = n")
for n in (2, 3, 4, 5):
    rng = random.Random(n)
    N = F.Dcount(n) + n + 1 + Delta(0, n) + n
    tab, B = F.dense(n, rng, True, N)
    b = F.endpoint(tab, B, n, n, rng, True)
    ok = V.series_order(tab.A, b, 2 * n + 4)
    A = tab.A.copy(); s = N - 2
    A[s, 1] = red(A[s, 1] + 1); A[s, 0] = red(A[s, 0] - 1)
    print("  n", n, "correct", ok, "changed", V.series_order(A, b, 2 * n + 4))
