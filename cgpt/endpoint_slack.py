"""Choose endpoint-layer nodes by solving the residual moment equations."""
from pathlib import Path
import sys
import json
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "realization/nonlinear/build"))
import plans
import nl
import game
import numpy as np


def adapted_second(e, seq, count, prep):
    def second(moments, seed, nodes):
        s = nl.NL(180, seed)
        s.linear = True
        s.q = -1
        s.UR = {j: nl.null(s.table(j)[0]) for j in range(e + 2)}
        s.UG = dict(s.UR)
        s.first_node = (1 - nodes[-1]) % nl.P
        s.run(seq[:-1])
        for _ in range(prep):
            nl.single(s, e)
        psi = moments(2 * e + 3)
        W = nl.cut(s.UR[e], [psi[k + 1:k + e + 2] * nl.IV[1:e + 2] % nl.P
                              for k in range(count)])
        if len(W) < count:
            raise nl.Fail("insufficient remaining dimension")
        W = W[:count]
        mat = nl.mulmod(W, np.array([psi[k:k + e + 1] for k in range(count + 1)]).T.copy())
        Q = nl.solve_left(mat[:, :count].T, (-mat[:, count]) % nl.P)
        if count == 1:
            xs = [(-int(Q[0])) % nl.P]
        else:
            xs = game.simple_roots(list(map(int, Q)) + [1], s.rnd)
        if len(xs) != count:
            raise nl.Fail("nonsplit polynomial")
        while len(s.UR[e]) > len(W):
            nl.single(s, e, W)
        ps = nl.suffix_products(xs)
        r = None
        for i, x in enumerate(xs):
            f = nl.functional(psi, ps[i + 1], e + 1)
            r = s.stage(x, e + 1, f, None if r is None else (-r) % nl.P)
            s.cutspaces(e + 1, f)
        assert not len(s.UR[e])
        return s.matrix(), s.c, s.z, r, e
    return second


def build(p, T, D, seed=0):
    n = (p - 1) // 2
    e = p - 2 - n
    plan = plans.dense_plan(n, T, D)
    seq = T[0, 0, e]['seq']
    w, premax = seq[-1][2:]
    for target in range(w // 2, 0, -1):
        for sd in range(seed, seed + 12):
            try:
                s, good = plans.first_part(plan, sd)
                for prep in range(premax + 1):
                    count = (w - prep) // 2
                    if count != target or n + 1 - count < len(good):
                        continue
                    try:
                        A, b, _ = nl.endpoint(s, n, good, count, adapted_second(e, seq, count, prep), sd)
                        return A, b, (sd, count, prep)
                    except (AssertionError, nl.Fail, ValueError, ZeroDivisionError):
                        continue
            except (AssertionError, nl.Fail, ValueError, ZeroDivisionError):
                continue
    raise ValueError("no valid layer found")


if __name__ == "__main__":
    T = plans.load()
    D = json.loads((Path(plans.HERE) / "dense_plans.json").read_text())
    for p in map(int, sys.argv[1:]):
        try:
            A, b, info = build(p, T, D)
            from series import series_order
            trees = nl.test_end(A, b, min(11, p))
            orders = [series_order(A, b, p, seed) for seed in (1, 7)]
            print(p, len(A), info, trees, orders, flush=True)
            assert not any(trees) and orders == [p, p]
        except ValueError as ex:
            print(p, ex, flush=True)
