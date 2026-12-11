"""Search over a small family of greedy policies (a policy maps k to a move sequence).

A policy has a weight vector w = (w_1..w_W) and bonuses (b_rep, b_spec, b_m2, b_m3). At each state it applies the
candidate move T (same generator as search.py) that maximizes
    score(T) = [ sum_j w_min(j - f, W) * (u_j(S) - u_j(T)) ] / (stages added) + bonuses,
where f is the front of S (largest j with u_j = 0) and u_j = dim U_j. Ties are broken at random.
The parameters are tuned by a (1+lambda) evolution strategy on the sum of stage counts over training values of k,
then the best policy is evaluated at the test values of k.
usage: python policy.py train_ks test_ks gens lam seed [out.json]   e.g. 8,10,12 16,20 40 4 1
"""
import sys
import json
import time
import numpy as np
from env import State, P
from search import moves

W = 8
NPAR = W + 4


def front(dims):
    f = -1
    for j, u in enumerate(dims):
        if u == 0:
            f = j
        else:
            break
    return f


def run_policy(theta, k, seed, maxstages=None):
    rng = np.random.default_rng(seed)
    S = State(k, rng)
    w = theta[:W]
    b = theta[W:]
    maxstages = maxstages or 4 * (k + 1) ** 2
    while not S.done():
        dims = S.dims()
        f = front(dims)
        best, bs = None, -1e18
        for T in moves(S, [1, 2, 3], -1, 2, 1, 1, rng):
            dT = T.dims()
            g = sum(w[min(j - f, W) - 1] * (dims[j] - dT[j]) for j in range(f + 1, k + 1))
            m = T.n - S.n
            kind = T.log[-1][-1]
            sc = g / m + (b[0] if kind == "rep" else 0) + (b[1] if kind == "spec" else 0) \
                + (b[2] if m == 2 else 0) + (b[3] if m == 3 else 0) + 1e-9 * rng.random()
            if sc > bs:
                best, bs = T, sc
        if best is None or best.n > maxstages:
            return 10 ** 6, S
        S = best
    return S.n, S


def evaluate(theta, ks, seed):
    return [run_policy(theta, k, seed)[0] for k in ks]


if __name__ == "__main__":
    train = [int(x) for x in sys.argv[1].split(",")]
    test = [int(x) for x in sys.argv[2].split(",")]
    gens, lam, seed = int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
    out = sys.argv[6] if len(sys.argv) > 6 else None
    rng = np.random.default_rng(seed)
    theta = np.concatenate([np.ones(W), np.zeros(4)])      # start: plain dimension decrease per stage
    t0 = time.time()
    cur = evaluate(theta, train, seed)
    print(f"gen 0 counts {cur} sum {sum(cur)} theta {np.round(theta, 3).tolist()} ({time.time()-t0:.0f}s)", flush=True)
    sigma = 0.5
    for g in range(1, gens + 1):
        improved = False
        for _ in range(lam):
            th = theta + sigma * rng.standard_normal(NPAR)
            c = evaluate(th, train, seed)
            if sum(c) <= sum(cur):
                if sum(c) < sum(cur):
                    improved = True
                theta, cur = th, c
        sigma = sigma * (1.3 if improved else 0.85)
        print(f"gen {g} counts {cur} sum {sum(cur)} sigma {sigma:.3f} theta {np.round(theta, 3).tolist()} "
              f"({time.time()-t0:.0f}s)", flush=True)
    res = {}
    for k in test:
        n, S = run_policy(theta, k, seed)
        res[k] = n
        print(f"test k {k}: {n} stages, d = {S.d()}", flush=True)
    if out:
        json.dump({"theta": theta.tolist(), "train": dict(zip(train, cur)), "test": res}, open(out, "w"))
