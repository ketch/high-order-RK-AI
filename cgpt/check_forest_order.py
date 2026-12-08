"""Check all classical rooted-tree order conditions by homogeneous forest spans."""
import sys
import numpy as np
from endpoint_slack import build, plans, game, nl, json, Path


@game.njit(cache=False)
def append_products(left, right, basis, active, prime):
    for a in left:
        for b in right:
            v = a * b % prime
            for k in range(len(v)):
                if not v[k]:
                    continue
                if not active[k]:
                    basis[k, k:] = v[k:] * game._inv(v[k]) % prime
                    active[k] = True
                    break
                v[k:] = (v[k:] - v[k] * basis[k, k:]) % prime


def check(A, b, order):
    """The last coordinate stores the exact coefficient of the forest monomial."""
    width = len(b) + 1
    forests = [np.ones((1, width), np.int64)]
    branches = []
    for degree in range(order):
        current = forests[degree]
        residual = (nl.mulmod(current[:, :-1], b[:, None])[:, 0] * (degree + 1)
                    - current[:, -1]) % nl.P
        if residual.any():
            return degree + 1
        if degree + 1 == order:
            break
        branches.append(np.column_stack((nl.mulmod(current[:, :-1], A.T.copy()),
                        current[:, -1] * int(nl.IV[degree + 1]) % nl.P)))
        basis = np.zeros((width, width), np.int64)
        active = np.zeros(width, np.bool_)
        for i, branch in enumerate(branches, 1):
            append_products(branch, forests[degree + 1 - i], basis, active, nl.P)
        forests.append(basis[active])
    return None


if __name__ == "__main__":
    T = plans.load()
    D = json.loads((Path(plans.HERE) / "dense_plans.json").read_text())
    for p in map(int, sys.argv[1:]):
        A, b, info = build(p, T, D)
        failure = check(A, b, p + 1)
        print(p, len(b), info, "first failing order", failure, flush=True)
        assert failure == p + 1
