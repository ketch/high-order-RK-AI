"""Sanity check of the span test: wrong variants of GOrd statements must be rejected."""
import random
from checkgen_engine import *
rng = random.Random(7)

def run(name, kind, concl, params):
    detected = False
    for (m, n, p, N) in params:
        L = N + 6
        ws = gord_words(p)
        H, cols = [], {}
        for s in range(len(ws) + 6):
            a = [[rng.randrange(P) for _ in range(L)] for _ in range(L)]
            c, d, b = rvec(L, rng), rvec(L, rng), rvec(L, rng)
            kind(N, c, d, a, b)
            R = gord_residuals(m, n, p, N, c, d, a, b)
            H.append([R[w] for w in ws])
            for k, v in concl(m, n, p, N, c, d, a, b).items():
                cols.setdefault(k, []).append(v)
        if span_test(H, cols):
            detected = True
    print(f"{name:<70} {'detected' if detected else 'NOT DETECTED'}")

free = lambda N, c, d, a, b: None
c1 = lambda N, c, d, a, b: c.__setitem__(1, 0)
prm = [(m, n, p, N) for m in (0, 1) for n in (0, 1) for p in (5, 6) for N in (3, 5, 8)]
run("peel with n instead of n+1", free,
    lambda m, n, p, N, c, d, a, b: gord_residuals(m, n, p - 1, N - 1, c, d, a, peelB(a, N, b)), prm)
run("dropFirst without d0 = 0", free,
    lambda m, n, p, N, c, d, a, b: gord_residuals(m, n, p, N - 1, shV(1, c), shV(1, d), shT(1, a), shV(1, b)), prm)
run("pair1_UL with catMom n (not n+1)", free,
    lambda m, n, p, N, c, d, a, b: {(i, j): (sum(U1q(a, c, N, b, i)[k] * V1q(a, c, d, j)[k] for k in range(N - 1))
        - inv(factorial(m)) * catMom(n, i + j + m)) % P for i in range(2) for j in range(2) if i + j + 3 <= p}, prm)
run("pair3_LR with printed V3 column A^t delta (t>=1), c1 = 0", c1,
    lambda m, n, p, N, c, d, a, b: {(t, tt): sum(U2r(a, c, N, n, b, t)[k] * actG(a, c, wA(tt), deltaV(a, c, m, d))[k]
        for k in range(N) if k != 1) % P for t in range(3) for tt in range(1, 3) if t + tt + 5 <= p}, prm)
run("pair1_LR with t+t'+4 <= p", free,
    lambda m, n, p, N, c, d, a, b: {(t, tt): sum(U1r(a, c, N, n, b, t)[k] * V1r(a, c, m, d, tt)[k]
        for k in range(N - 1)) % P for t in range(3) for tt in range(3) if t + tt + 4 <= p}, prm)
