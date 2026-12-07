"""Classical order conditions b.Phi(tree) = 1/gamma(tree), all rooted trees up to a given order; own tree generator."""
import sys, random, itertools
from functools import lru_cache
def trees(N):
    """list over orders 1..N of trees as sorted tuples of subtree ids; ids are global"""
    allT = []; byord = [[]]; counts = []
    for n in range(1, N + 1):
        new = []
        def rec(rem, maxid, cur):
            if rem == 0: new.append(tuple(cur)); return
            for i in range(min(maxid, len(allT) - 1), -1, -1):
                if allT[i][0] <= rem: rec(rem - allT[i][0], i, cur + [i])
        rec(n - 1, len(allT) - 1, [])
        ids = []
        tmp = []
        for ch in new:
            g = n; cat = sum(allT[i][0] > 1 for i in ch) <= 1 and all(allT[i][3] for i in ch)
            for i in ch: g *= allT[i][2]
            tmp.append((n, ch, g, cat))
        allT.extend(tmp); counts.append(len(new))
    assert counts == [1, 1, 2, 4, 9, 20, 48, 115, 286, 719, 1842][:N], counts
    return allT
def test_mod(A, b, N):
    import numpy as np
    from core import mm, P, inv
    T = trees(N); n = len(A); Aw = []; viol = [[0, 0] for _ in range(N)]
    for o, ch, g, cat in T:
        x = np.ones(n, np.int64)
        for i in ch: x = x * Aw[i] % P
        if (int(mm(b[None, :], x[:, None])[0, 0]) - inv(g)) % P: viol[o - 1][0 if cat else 1] += 1
        Aw.append(mm(A, x[:, None])[:, 0] if o < N else None)
    return [tuple(v) for v in viol]
def test_mp(A, b, N):
    import mpmath as mp
    T = trees(N); n = len(A); Aw = []; m = [[mp.mpf(0), mp.mpf(0)] for _ in range(N)]
    for o, ch, g, cat in T:
        x = [mp.mpf(1)] * n
        for i in ch: x = [u * v for u, v in zip(x, Aw[i])]
        q = 0 if cat else 1; m[o - 1][q] = max(m[o - 1][q], abs(mp.fdot(b, x) - mp.mpf(1) / g))
        Aw.append([mp.fdot(r, x) for r in A] if o < N else None)
    return m
if __name__ == "__main__":
    from core import *; from systems import SEQ
    for e in [int(x) for x in sys.argv[1:]]:
        for seed in (1, 2):
            rnd = random.Random(seed); kb = f"{e}b"
            S1 = build_seq(SEQ[str(e)], e, rnd).full()
            S2 = build_seq(SEQ[str(e)], e, rnd).full(); u = ""
            try: A, b, info = join_repaired(S1, e, S2, e, rnd)
            except AssertionError as ex: S2 = build_seq(SEQ[kb], e, rnd).full(); A, b, info = join_repaired(S1, e, S2, e, rnd); u = " (second system: b)"
            assert order(A, b, 2 * e + 3) == 2 * e + 2; v = test_mod(A, b, 9); co = next((i for i, x in enumerate(v) if any(x)), 9)
            print(f"joined {e},{e}{u}, first base {SEQ[str(e)][1]}, {len(A)} stages, linear order {2*e+2}, seed {seed}: violated (caterpillar, other) orders 1..9 {v}: classical order {'>= 9' if co == 9 else co}", flush=True)
