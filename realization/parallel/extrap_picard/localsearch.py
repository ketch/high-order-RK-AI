"""Local search over chain skeletons with free b (order p, classical or linear), started from GBS or truncated GBS.
Usage: python3 localsearch.py p {cl|lin} {gbs|trunc} SEED ITERS KINDS NLIST
State: length m_c >= 0 for each chain type c = (kind, H) of the library (prefix of that chain). Feasible = the
order-p conditions (linear in b) are consistent on the stages used (mod prime, after random projection).
Moves: (1) remove the last stage of a chain if still feasible; (2) otherwise a plateau move: one stage less on
chain a and one more on chain b, accepted if feasible. Reports the smallest total found and its chains."""
import sys, numpy as np, skel
from fractions import Fraction as Fr
from math import ceil

p = int(sys.argv[1]); lin = sys.argv[2] == 'lin'; start = sys.argv[3]; seed = int(sys.argv[4])
iters = int(sys.argv[5]); kinds = sys.argv[6].split(','); Ns = sys.argv[7].split(',')
L = p - 1
Hs = [Fr(n[1:]) if n.startswith('H') else Fr(1, int(n)) for n in Ns]
lib = [(k, H, L) for k in kinds for H in Hs]
A, where = skel.build_A(lib)
T = skel.trees_upto(p, caterpillar=lin)
M = np.concatenate([skel.phi_mod(A, T), skel.rhs_mod(T)[:, None]], axis=1)
P = skel.project(M, min(len(A) + 12, len(T)), seed=seed + 1000)
idx = {(ci, j): i for i, (ci, j) in enumerate(where) if ci >= 0}
print(f'p={p} {"linear" if lin else "classical"} library {len(lib)} chains, {len(A)} stages, rank {skel.rank_mod(P[:, :-1])}',
      flush=True)


def cols(m):
    return [0] + [idx[(c, j)] for c in range(len(lib)) for j in range(1, m[c] + 1)]


def feas(m):
    if max(m) > L:
        return False
    return skel.feasible(P, cols(m))[1]


m = [0] * len(lib)
r = p // 2 if p % 2 == 0 else (p + 1) // 2
for n in range(2, 2 * r + 1, 2):
    key = ('mid', Fr(1, n))
    ci = [i for i, (k, H, _) in enumerate(lib) if (k, H) == key][0]
    m[ci] = n - 1
if p % 2 == 1:
    ci = [i for i, (k, H, _) in enumerate(lib) if (k, H) == ('mid', Fr(1, 2 * r))][0]
    m[ci] = 2 * r - 2
assert feas(m), 'start infeasible'
rng = np.random.default_rng(seed)
best = (sum(m), list(m))
print('start', sum(m) + 1, 'stages', flush=True)
for it in range(iters):
    # (1) greedy removals
    order = rng.permutation(len(lib))
    improved = True
    while improved:
        improved = False
        for c in order:
            if m[c] > 0:
                m2 = list(m); m2[c] -= 1
                if feas(m2):
                    m = m2; improved = True
    if sum(m) < best[0]:
        best = (sum(m), list(m))
        used = [(lib[i][0], str(lib[i][1]), m[i]) for i in range(len(lib)) if m[i]]
        print(f'iter {it}: s={sum(m) + 1} procs={ceil(sum(m) / L)} {used}', flush=True)
    # (2) plateau moves
    for _ in range(50):
        a = rng.choice([i for i in range(len(lib)) if m[i] > 0]); b = rng.integers(len(lib))
        if a == b:
            continue
        m2 = list(m); m2[a] -= 1; m2[b] += 1
        if feas(m2):
            m = m2
            break
s = best[0] + 1
used = [(lib[i][0], str(lib[i][1]), best[1][i]) for i in range(len(lib)) if best[1][i]]
print(f'BEST s={s} procs={ceil(best[0] / L)} {used}')
