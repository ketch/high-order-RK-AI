"""Sanity check of the test harness: deliberately wrong variants of a few statements must fail."""
import random
from checkgen_engine import *
rng = random.Random(1)
L = 8
a = [[rng.randrange(P) for _ in range(L)] for _ in range(L)]
c, d, b = (rvec(L, rng) for _ in range(3))
res = {}
def chk(name, cond): res.setdefault(name, []).append(cond)
for N in range(0, L + 1):
    for t in range(0, L):
        M = N - t - 2
        if M >= 0:
            chk("U1r_pivot with c(M+t+1)", U1r(a, c, N, 0, b, t)[M] == (1 - c[M + t + 1]) * bPow(a, N, b, t + 1)[M] % P)
            chk("U1r_pivot with bPow t", U1r(a, c, N, 0, b, t)[M] == (1 - c[M + t]) * bPow(a, N, b, t)[M] % P)
        for k in range(L):
            if N <= k + t:  # no k < N
                chk("U2r_vanish without k<N", U2r(a, c, N, 0, b, t)[k] == 0)
            if N <= k + t + 2 and k < N:
                chk("U1r_vanish one stage earlier", U1r(a, c, N, 0, b, t)[k] == 0)
for t in range(0, L - 1):
    chk("V2r_pivot at t", V2r(a, c, 0, d, t)[t] == c[1] * iterA(a, t, d)[t] % P)
    chk("printed V3 (A^t delta) vanishes at 1 for t>=1 when c1=0",
        (lambda cc: actG(a, cc, wA(t), deltaV(a, cc, 0, d))[1] == 0)([c[0], 0] + c[2:]) if t >= 1 else True)
for k, v in res.items():
    print(f"{k:<60} {'detected (some case fails)' if not all(v) else 'NOT DETECTED'}")
