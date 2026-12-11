"""Odd-step midpoint skeleton: explicit midpoint chains with n = 3, 5, ..., 2r-1 steps of size H = 1/n, each chain
keeping its n-1 internal stages y_1..y_{n-1} (the chain with n = 1 is the Euler step y0 + f(y0), which needs no stage
beyond stage 1), with weights b solved exactly for classical order p = 2r-1.
Usage: python3 odd_gbs.py R [OUTDIR] [--nocheck-next]
Steps: (1) choose a row basis of the order-p conditions mod a prime, solve those rows exactly over Q;
(2) verify b.Phi(t) = 1/gamma(t) exactly for every tree of order <= p, and count violations at order p+1;
(3) levels, McNaughton schedule in p steps on ceil((r^2-r)/(p-1)) = ceil(r/2) processors, checked;
(4) write the method file (a i j value / b i value)."""
import sys, os, time, numpy as np, skel
from fractions import Fraction as Fr
from math import ceil

R = int(sys.argv[1]); outdir = sys.argv[2] if len(sys.argv) > 2 and not sys.argv[2].startswith('--') else None
nonext = '--nocheck-next' in sys.argv
p = 2 * R - 1
t0 = time.time()
chains = [('mid', Fr(1, n), n - 1) for n in range(3, 2 * R, 2)]
A, where = skel.build_A(chains)
s = len(A)
T = skel.trees_upto(p if nonext else p + 1)
Tp = [t for t in T if t[0] <= p]
# (1) row basis mod Q
M = np.concatenate([skel.phi_mod(A, Tp), skel.rhs_mod(Tp)[:, None]], axis=1)
rk = skel.rank_mod(M[:, :-1]); rk2 = skel.rank_mod(M)
print(f'R={R} p={p} stages {s}: rank mod Q of order-{p} conditions {rk}, augmented {rk2}', flush=True)
assert rk == rk2, 'inconsistent mod Q'
# pick independent rows greedily (mod Q)
chosen = []; basis = np.zeros((0, s), dtype=np.int64)
for i in range(len(Tp)):
    test = np.vstack([basis, M[i:i + 1, :-1]])
    if skel.rank_mod(test) > basis.shape[0]:
        basis = test; chosen.append(i)
        if len(chosen) == rk:
            break
sub = [Tp[i] for i in chosen]
# exact solve on chosen rows: need exact Phi for these trees -> compute via full recursion on needed subtrees
b, rank, nullity = skel.exact_solve(A, Tp[:max(chosen) + 1], None)
assert b is not None
print(f'exact solve: rank {rank}, nullity {nullity} ({time.time() - t0:.1f} s)', flush=True)
# (2) exact verification
rep = skel.exact_order_report(A, b, T)
okp = all(rep[n][1] == 0 for n in range(1, p + 1))
print('order report (order: trees, violated):', {n: rep[n] for n in sorted(rep)}, flush=True)
print(f'all trees of order <= {p} hold exactly: {okp}' + ('' if nonext else
      f'; order {p + 1}: {rep[p + 1][1]} of {rep[p + 1][0]} violated'))
# (3) levels and schedule
lev = skel.levels(A)
depth = max(lev) + 1
sizes = [lev.count(L) for L in range(depth)]
steps, nproc = skel.mcnaughton(chains, p)
assert skel.check_schedule(A, steps)
widths = [steps.count(k) for k in range(p)]
print(f'depth {depth}, level sizes {sizes}; McNaughton schedule widths {widths}, processors {nproc} '
      f'(ceil(R/2) = {ceil(R / 2)}); time {time.time() - t0:.1f} s')
nzb = sum(1 for x in b if x != 0)
print(f'nonzero weights: {nzb} of {s}; b = {[str(x) for x in b]}')
if outdir and okp:
    path = os.path.join(outdir, f's{s}_p{p}_d{depth}_oddgbs{"".join(str(n) for n in range(3, 2 * R, 2))}_exact.txt')
    hdr = [f'{s} stages, classical order {p} (exact rational; all trees of order <= {p} hold exactly'
           + ('' if nonext else f', {rep[p + 1][1]} of {rep[p + 1][0]} order-{p + 1} conditions fail') + ')',
           f'source: realization/parallel/extrap_picard/odd_gbs.py {R}: explicit midpoint chains with n = '
           f'{", ".join(str(n) for n in range(3, 2 * R, 2))} steps of size 1/n (stages y_1..y_(n-1)), weights b solved exactly',
           'residual: 0 (exact)',
           f'depth {depth}, level sizes {sizes}',
           f'schedule in {p} steps on {nproc} processors (McNaughton wrap-around), step of each stage 1..{s}: '
           + ' '.join(str(x) for x in steps)]
    skel.write_method(path, A, b, hdr)
    print('wrote', path)
