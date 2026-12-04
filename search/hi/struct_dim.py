"""Local dimension of the structured solution set at a stored method (order-11 searcher, 2026-12-04).

Maps a stored tableau (rkjit layout) to the parameters z of structured2.System for a design (free entries
of each row, free nodes, weight splits), checks that x(z) reproduces the tableau, and prints the singular
values of the structured Jacobian dr/dz (order conditions, consistency rows, D(1)). Local dimension =
nparams - numerical rank (read off at the largest gap; printed so the reader can judge).

Usage: python struct_dim.py DESIGN SOLUTION_FILE [...more solution files]
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import designs_hi  # noqa: E402
from structured2 import System  # noqa: E402


def load(f):
    x = np.loadtxt(f, comments="#").ravel()
    s = int(round((-1 + np.sqrt(1 + 8 * len(x))) / 2))
    A = np.zeros((s, s))
    il = np.tril_indices(s, -1)
    A[il] = x[:len(il[0])]
    return A, x[len(il[0]):]


def z_of(S, A, b):
    z = np.zeros(S.nparams)
    for i in range(1, S.s):
        a0, a1 = S.offsets[("z", i)]
        piv = S.plan[i][1]
        free = [j for j in range(i) if j not in piv]
        z[a0:a1] = A[i, free]
    for i in S.free_nodes:
        z[S.offsets[("c", i)][0]] = A[i].sum()
    for gi, (_, st, _) in enumerate(S.groups):
        a0, a1 = S.offsets[("b", gi)]
        z[a0:a1] = b[list(st)[:-1]]
    return z


def main():
    S = System(designs_hi.DESIGNS[sys.argv[1]], 11)
    for f in sys.argv[2:]:
        A, b = load(f)
        z = z_of(S, A, b)
        A2, b2, c2, cons = (np.asarray(v) for v in S.build(z))
        err = max(np.abs(A2 - A).max(), np.abs(b2 - b).max())
        r = S.res(z)
        J = S.jac(z)
        sv = np.linalg.svd(J, compute_uv=False)
        rel = sv / sv[0]
        k = int(np.argmax(rel[:-1] / np.maximum(rel[1:], 1e-300))) + 1
        print(f"{os.path.basename(f)}: nparams {S.nparams}, |x(z)-x| {err:.1e}, max|r| {np.abs(r).max():.1e}, "
              f"rank at largest gap {k} (gap {rel[k-1]/rel[k]:.1e}), local dim {S.nparams - k}")
        print("   sv/sv0 tail:", " ".join(f"{v:.1e}" for v in rel[max(0, k - 6):]))


if __name__ == "__main__":
    main()
