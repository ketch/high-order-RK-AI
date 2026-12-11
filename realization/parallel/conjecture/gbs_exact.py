"""Exact (rational) GBS extrapolation tableau: explicit midpoint rule without smoothing, step numbers n in NS (even),
extrapolated in h^2 (the construction of checks/literature_a/CHECK.md, Section 3), written as one explicit RK tableau,
plus a schedule on P processors in depth steps (stage 1 alone at step 0) found by McNaughton's wrap-around rule, and a
check of that schedule (every dependency at an earlier step, at most P stages per step).
Usage: python3 gbs_exact.py OUTFILE P n1 n2 ... (e.g. 3 2 4 6 8 10)."""
import sys
from fractions import Fraction as Fr

out = sys.argv[1]; P = int(sys.argv[2]); ns = [int(v) for v in sys.argv[3:]]
assert all(n % 2 == 0 for n in ns) and len(set(ns)) == len(ns)
# stages: 1 = root; chain stages appended chain by chain
A = {}; b = {1: Fr(0)}; chains = []
s = 1
x = [Fr(1, n * n) for n in ns]
gam = []
for j in range(len(ns)):
    g = Fr(1)
    for i in range(len(ns)):
        if i != j: g *= x[i] / (x[i] - x[j])
    gam.append(g)
assert sum(gam) == 1
for jj, n in enumerate(ns):
    H = Fr(1, n)
    ids = list(range(s + 1, s + n)); s += n - 1; chains.append(ids)
    ys = [dict(), {1: H}]                         # coefficient vectors of y_0, y_1 (stage -> coefficient)
    for k in range(1, n):                         # y_(k+1) = y_(k-1) + 2H K(Y_k)
        d = dict(ys[k - 1]); d[ids[k - 1]] = d.get(ids[k - 1], 0) + 2 * H; ys.append(d)
    for k in range(1, n):
        A[ids[k - 1]] = dict(ys[k])               # stage Y_k evaluates f(y_k)
    for st, v in ys[n].items():
        b[st] = b.get(st, 0) + gam[jj] * v
for i in range(1, s + 1): b.setdefault(i, Fr(0))
# McNaughton wrap-around schedule: T = max chain length time slots (steps 1..T) per processor
T = max(len(c) for c in chains); depth = T + 1
step = {1: 0}; proc, t = 0, 0
for c in sorted(chains, key=len, reverse=True):
    L = len(c)
    if t + L <= T:
        for k, st in enumerate(c): step[st] = 1 + t + k
        t += L
    else:
        first = T - t                              # tasks that fit at the end of processor `proc`
        rest = L - first                           # go to the start of processor proc+1
        for k, st in enumerate(c[:rest]): step[st] = 1 + k
        for k, st in enumerate(c[rest:]): step[st] = 1 + t + k
        proc += 1; t = rest
    if t == T: proc += 1; t = 0
assert len(step) == s
for i, row in A.items():
    for j, v in row.items():
        if v != 0: assert step[j] < step[i], (i, j)
width = [sum(1 for v in step.values() if v == k) for k in range(depth)]
assert max(width[1:]) <= P, width
# longest-chain levels (for the record)
lev = {}
for i in range(1, s + 1):
    lev[i] = max([lev[j] + 1 for j, v in A.get(i, {}).items() if v != 0], default=0)
p = 2 * len(ns)
with open(out, 'w') as f:
    f.write(f"# explicit RK, {s} stages, classical order {p}: GBS extrapolation (explicit midpoint, no smoothing step), step numbers {ns}, exact rationals\n")
    f.write(f"# depth {max(lev.values()) + 1}; longest-chain level sizes {[sum(1 for v in lev.values() if v == L) for L in range(max(lev.values()) + 1)]}; "
            f"schedule (McNaughton) step sizes {width} on {P} processors in {depth} steps; steps by stage {[step[i] for i in range(1, s + 1)]}\n")
    f.write("# source: realization/parallel/conjecture/gbs_exact.py (construction and schedule proof: realization/checks/literature_a/CHECK.md, Section 3)\n")
    for i in range(2, s + 1):
        for j in range(1, i):
            v = A.get(i, {}).get(j, 0)
            if v != 0: f.write(f"a {i} {j} {v}\n")
    for i in range(1, s + 1): f.write(f"b {i} {b[i]}\n")
print(out, 's =', s, 'schedule widths', width, 'levels', max(lev.values()) + 1)
