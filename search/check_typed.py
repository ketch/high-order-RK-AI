"""Checks for typed.py on the known methods.

1. The recursion for M'_k (with numerical-rank bases, no truncation) gives the same type as the
   tree-by-tree computation in khashin_type.py: Khashin and Moenius (9,13) 1,1,2,2,2,2,1,1.
2. The typed residual vanishes (to rounding) for the correct type, and does not for a tighter one.
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from remove_stage import load_khashin, load_moenius  # noqa: E402
from rkorder import pack  # noqa: E402
from typed import level_generators, make_typed_residual, parse_type  # noqa: E402
import jax.numpy as jnp  # noqa: E402


def recursion_type(A, b, kmax, tol=1e-9):
    s = len(b)
    n = s + 1
    At = np.zeros((n, n))
    At[:s, :s] = A
    At[s, :s] = b
    ct = At @ np.ones(n)
    w2 = 2 * At @ ct - ct ** 2
    B = {2: (w2 / np.linalg.norm(w2))[:, None]}
    dims = {2: 1}
    for k in range(3, kmax + 1):
        C = np.asarray(level_generators(k, {i: jnp.asarray(v) for i, v in B.items()},
                                        jnp.asarray(ct), jnp.asarray(At), n))
        U, S, _ = np.linalg.svd(C, full_matrices=False)
        rank = int(np.sum(S > tol * S[0]))
        print(f"   k={k}: rank {rank}, kept sv {S[rank - 1] / S[0]:.2e}, next {S[rank] / S[0] if rank < len(S) else 0:.2e}")
        B[k] = U[:, :rank]
        dims[k] = rank
    return [dims[2]] + [dims[k] - dims[k - 1] for k in range(3, kmax + 1)]


def main():
    for name, (A, b) in [("khashin", load_khashin()), ("moenius:10", load_moenius(10))]:
        print(name)
        t = recursion_type(A, b, 9)
        print(f"  recursion type r_2..r_9 = {t}")
        assert t == [1, 1, 2, 2, 2, 2, 1, 1], t
        x = pack(A, b)
        for typ, expect_zero in [("1,2,2,2,2,1", True), ("1,2,2,2,1,1", False), ("1,1,2,2,2,1", False)]:
            r, kmax = parse_type(typ, 9)
            F, J, T, m, q, nord = make_typed_residual(13, 9, r, kmax, seed=1)
            tr = np.asarray(T(x))
            print(f"  type {typ}: max |rank residual| = {np.max(np.abs(tr)):.2e}  (m = {m})")
            if expect_zero:
                assert np.max(np.abs(tr)) < 1e-6
            else:
                assert np.max(np.abs(tr)) > 1e-4
    print("all checks passed")


if __name__ == "__main__":
    main()
