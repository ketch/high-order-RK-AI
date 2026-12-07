"""Theorem 1 with its own orders (tau = v = n in layer n), k given; join with itself, e = e' = k.
theta = True: a random null row is added whenever a row is not unique (see CHECK.md, z_s != 0)."""
import sys, random, time
from core import *
T = lambda m: m * (m + 1) // 2
def r(i):
    m = 0
    while T(m) < i: m += 1
    return m
def build(k, theta, seed):
    rnd = random.Random(seed); s = Sys([[0]]); h = k + r(k) - 1; f = 0
    for n in range(1, h + 1):
        layer(s, f, n, n, rnd, theta)
        if (f + 1) + r(f + 1) - 1 <= n and f < k: f += 1
    assert f == k; return s
if __name__ == "__main__":
    for k in [int(x) for x in sys.argv[1:]]:
        N1 = 1 + sum(r(i) for i in range(1, k + 1)) + T(r(k) - 1)
        for theta in (False, True):
            t = time.time(); s = build(k, theta, 10 * k + theta); A = s.full(); assert len(A) == N1 and len(set(s.c)) == N1
            pr = profile(A, k + 1); assert all(o for _, o in pr[:k + 1]) and not pr[k + 1][1]
            zu = zero_units(A, k); rnd = random.Random(k); J = join(A, k, A, k, rnd, theta); bad = int((J[3] == 0).sum())
            msg = f"z=0 at {bad} stages"
            if bad == 0:
                A2, b2 = normalize(*J); p = order(A2, b2, 2 * k + 3); assert p == 2 * k + 2; msg = f"ordinary tableau, {len(A2)} stages, order exactly {p}"
            print(f"k={k} theta={theta}: N1={N1}, dim E_k={pr[k][0]}, admissible at k not k+1, all z_s != 0; unit columns in F_k: {len(zu)}; joined: {msg} [{time.time()-t:.1f}s]", flush=True)
