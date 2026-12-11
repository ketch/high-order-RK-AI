"""The pipeline of Theorem 1 of ../quadratic/construct/NOTES.md, built in the environment of env.py.

Layer n = 1..h (h = k + r_k - 1) has the stages i = f_(n-1)+1..n with fresh nodes x_i, order min(i, k) and
functional psi_n p_i, psi_n = nu o J^(h-n) on P_n (nu random on P_h), p_i = prod_(i < u <= n) (t - x_u).
usage: python pipeline.py k [seed]   (prints the count, N1(k) and the verification)
"""
import sys
import numpy as np
from env import State, verify, P, INV, _tables
import env


def r_(i):
    r = 0
    while r * (r + 1) // 2 < i:
        r += 1
    return r


def N1(k):
    return 1 + sum(r_(i) for i in range(1, k + 1)) + (r_(k) - 1) * r_(k) // 2


def polymul_lin(p, x):
    """p * (t - x), coefficient lists (python ints mod P)"""
    out = [0] * (len(p) + 1)
    for i, a in enumerate(p):
        out[i + 1] = (out[i + 1] + a) % P
        out[i] = (out[i] - x * a) % P
    return out


def J_pow(f, a):
    """J^a f for a coefficient list f"""
    out = list(f)
    for _ in range(a):
        out = [0] + [out[i] * pow(i + 1, P - 2, P) % P for i in range(len(out))]
    return out


def layers(k):
    h = k + r_(k) - 1
    f = [0] * (h + 1)
    for n in range(1, h + 1):
        f[n] = sum(1 for i in range(1, k + 1) if i + r_(i) - 1 <= n)
    return h, [(n, list(range(f[n - 1] + 1, n + 1))) for n in range(1, h + 1)]


def build(k, rng, stop=None, check=True):
    """Pipeline state; stop = number of stages after which to stop (None = all)."""
    S = State(k, rng)
    h, L = layers(k)
    nu = [int(v) for v in rng.integers(1, P, size=h + 1)]
    for n, stages in L:
        xs = {i: int(rng.integers(2, P)) for i in stages}
        for i in stages:
            if stop is not None and S.n >= stop:
                return S
            p = [1]
            for u in stages:
                if u > i:
                    p = polymul_lin(p, xs[u])
            H = min(i, k)
            mom = np.zeros(H + 1, dtype=np.int64)
            for j in range(H + 1):
                g = J_pow([0] * j + p, h - n)        # J^(h-n) (t^j p_i)
                mom[j] = sum(gi * nu[d] for d, gi in enumerate(g)) % P
            if check and not S.useful(mom, H):
                # useless stage: still added (the construction says it is needed at higher levels only if i > k)
                pass
            if S.add_stage(xs[i], H, mom, extend=False) is None:
                raise RuntimeError(f"pipeline stage {i} of layer {n} not realizable")
            S.log.append(("pipe", xs[i], n, i))
    return S


if __name__ == "__main__":
    k = int(sys.argv[1])
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 0
    rng = np.random.default_rng(seed)
    S = build(k, rng)
    print(f"k {k} pipeline stages {S.n} N1(k) {N1(k)} done {S.done()} verify {verify(S) if k <= 16 else 'skipped'} d {S.d()}")
