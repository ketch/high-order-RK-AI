"""Depth and level widths of the linear-order construction of ../quadratic/lower/NOTES.md, Theorem 1
(k = M(M+1)/2, linear order p = k+1, n = 1 + M(M+1)(4M-1)/6 stages), built modulo the prime 2^31-1 by
../quadratic/lower/build.py. An entry is a dependency iff it is nonzero modulo the prime (a nonzero residue means a
nonzero rational entry; a zero residue could hide a nonzero rational entry with probability about n^2/2^31).
Also checks the schedule of DEPTH_OF_CONSTRUCTION.md: block m occupies steps D+1..D+h (h = 2m-1, D = (m-1)^2);
the stages are assigned to steps from the layer structure and every dependency must go to an earlier step.
Usage: python3 depth_of_construction.py Mmax"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'quadratic', 'lower'))
import numpy as np
from build import build
for M in range(1, int(sys.argv[1]) + 1):
    plan = [(m, [list(range(2 * m - 1, 0, -1))]) for m in range(1, M + 1)]
    A, k = build(plan, seed=M); n = len(A)
    assert n == 1 + M * (M + 1) * (4 * M - 1) // 6 and k == M * (M + 1) // 2
    lev = [0] * n
    for i in range(1, n):
        pr = np.nonzero(A[i, :i])[0]
        lev[i] = max([lev[j] + 1 for j in pr] + [0])
    depth = max(lev) + 1; widths = [lev.count(L) for L in range(depth)]
    # the schedule of the note: stages are added block by block (m = 1..M), layer by layer (l = h-1 down to 0),
    # stage i = 1..h-l inside layer l; stage 1 of a layer goes to step D+1, stage i >= 2 of layer l to step D+h-l
    step = [0]; idx = 1
    for m in range(1, M + 1):
        h = 2 * m - 1; D = (m - 1) ** 2
        for l in range(h - 1, -1, -1):
            for i in range(1, h - l + 1):
                step.append(D + 1 if i == 1 else D + h - l); idx += 1
    assert idx == n
    ok = all(step[j] < step[i] for i in range(n) for j in np.nonzero(A[i, :i])[0])
    sw = [step.count(t) for t in range(max(step) + 1)]
    print(f"M={M}: linear order p={k+1}, stages={n}, depth={depth} (M^2+1={M*M+1}, 2p-1-M={2*(k+1)-1-M}), "
          f"max level width={max(widths)}, schedule valid={ok}, schedule steps={len(sw)}, max per step={max(sw)} (2M-1={2*M-1})")
