"""Checker B: levels of the matrices of ../../quadratic/lower/build.py (construction of LOWER, Theorem 1), M = 1..Mmax,
two seeds each; compares the level of every stage with the step assigned in DEPTH_OF_CONSTRUCTION.md and reports the
level widths. Entries modulo 2^31-1 (a zero residue could hide a nonzero rational entry)."""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'quadratic', 'lower'))
import numpy as np
from build import build
for M in range(1, int(sys.argv[1]) + 1):
    for seed in (11, 12):
        A, k = build([(m, [list(range(2 * m - 1, 0, -1))]) for m in range(1, M + 1)], seed=seed); n = len(A)
        lev = [0] * n
        for i in range(1, n):
            lev[i] = max([lev[j] + 1 for j in np.nonzero(A[i, :i])[0]], default=0)
        step = [0]
        for m in range(1, M + 1):
            h = 2 * m - 1; D = (m - 1) ** 2
            for l in range(h - 1, -1, -1):
                step += [D + 1 if i == 1 else D + h - l for i in range(1, h - l + 1)]
        eq = sum(1 for i in range(n) if lev[i] == step[i]); le = all(lev[i] <= step[i] for i in range(n))
        W = [lev.count(L) for L in range(max(lev) + 1)]
        print(f"M={M} seed={seed}: n={n}, p={k+1}, depth={max(lev)+1} (M^2+1={M*M+1}), level==step for {eq}/{n} stages, "
              f"level<=step: {le}, max level width {max(W)} (2M-1={2*M-1}), widths {W if M <= 4 else W[-2*M+1:]}")
