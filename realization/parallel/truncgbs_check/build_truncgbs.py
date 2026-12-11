"""Part (3): rebuild the truncated-GBS construction from scratch.
Usage: python3 build_truncgbs.py R [STORED_FILE]
1. GBS(2,4,...,2R) as one explicit RK tableau: for each n, the explicit midpoint rule with n steps of size H = 1/n,
   started with an Euler step and without smoothing step: y_1 = y_0 + H f(y_0), y_(k+1) = y_(k-1) + 2H f(y_k);
   the stages are y_0 (shared, stage 1) and y_1..y_(n-1) of each chain; y_n is the chain's result. Extrapolation
   weights w_j from the Vandermonde system sum_j w_j = 1, sum_j w_j n_j^(-2k) = 0 (k = 1..R-1), solved exactly.
   Control: the full tableau has classical order exactly 2R.
2. Delete the last stage (y_(2R-1)) of the n = 2R chain; solve the order conditions of order <= 2R-1 for b exactly
   (incremental Gaussian elimination over Q; report rank and consistency; uniqueness = full column rank).
3. Check the order of the result (all trees of order <= 2R-1 hold, count failures at 2R), depth, an own schedule on
   ceil((R+1)/2) processors, and compare with STORED_FILE if given. Writes methods/s{s}_p{2R-1}_..._own.txt."""
import sys, time
from fractions import Fraction as Fr
from math import ceil
from rkx import (trees_by_order, order_report, levels, edf_schedule, check_schedule, counting_bound, read_tableau,
                 write_tableau, Weights, gamma, tree_order)

t0 = time.time()
R = int(sys.argv[1]); stored = sys.argv[2] if len(sys.argv) > 2 else None
ns = [2 * j for j in range(1, R + 1)]
p = 2 * R


def solve_exact(M, rhs):
    """Gauss-Jordan over Q; returns (rank, consistent, solution or None)."""
    ncol = len(M[0]); piv = {}   # col -> (row, rhs), row normalized with 1 at col, zero at other pivot cols
    consistent = True
    sol_full = None
    for row, r in zip(M, rhs):
        if sol_full is not None:          # full column rank reached: the remaining rows only need checking
            if sum((x * y for x, y in zip(row, sol_full)), Fr(0)) != r:
                consistent = False
            continue
        row = list(row)
        for c, (prow, pr) in piv.items():
            f = row[c]
            if f != 0:
                row = [x - f * y for x, y in zip(row, prow)]; r = r - f * pr
        nz = [c for c in range(ncol) if row[c] != 0]
        if not nz:
            if r != 0:
                consistent = False
            continue
        c = nz[0]; f = row[c]
        row = [x / f for x in row]; r = r / f
        for c2 in list(piv):
            prow, pr = piv[c2]; g = prow[c]
            if g != 0:
                piv[c2] = ([x - g * y for x, y in zip(prow, row)], pr - g * r)
        piv[c] = (row, r)
        if len(piv) == ncol:
            sol_full = [piv[c][1] for c in range(ncol)]
    rank = len(piv)
    sol = None
    if consistent and rank == ncol:
        sol = [piv[c][1] for c in range(ncol)]
    return rank, consistent, sol


# --- 1. GBS tableau
w = None
V = [[Fr(1, n) ** (2 * k) for n in ns] for k in range(R)]
rk, cons, w = solve_exact(V, [Fr(1)] + [Fr(0)] * (R - 1))
assert cons and rk == R
A = {}; b = [Fr(0)]; s = 1; chains = []
for n, wj in zip(ns, w):
    H = Fr(1, n)
    ids = list(range(s, s + n - 1)); s += n - 1; chains.append(ids)
    b += [Fr(0)] * (n - 1)
    y = [{}, {0: H}]                          # increments y_k - y_0 as {stage: coeff}; stage of y_k is ids[k-1]
    for k in range(1, n):
        nxt = dict(y[k - 1]); nxt[ids[k - 1]] = nxt.get(ids[k - 1], Fr(0)) + 2 * H; y.append(nxt)
    for k in range(1, n):
        A[ids[k - 1]] = {j: v for j, v in y[k].items() if v != 0}
    # y_n = y_0 + increment; the y_0 terms carry total weight sum_j w_j = 1, i.e. the "y_n +" of the RK update
    for j, v in y[n].items():
        b[j] += wj * v
import os
LIGHT = os.environ.get('LIGHT') == '1'   # large R: trees only through order 2R-1, no GBS control, and at order 2R
                                          # only the tall tree (bushy chain) is tested
if LIGHT:
    T = trees_by_order(p - 1)
    tall = ()
    for _ in range(p - 1):
        tall = (tall,)
    assert tree_order(tall) == p
    print(f'LIGHT mode: GBS{tuple(ns)} built ({s} stages); GBS order not re-checked')
else:
    T = trees_by_order(p + 1)
    rep = order_report(s, A, b, T, p + 1)
    assert all(rep[q][0] == rep[q][1] for q in range(1, p + 1)) and rep[p + 1][1] < rep[p + 1][0], rep
if not LIGHT: print(f'GBS{tuple(ns)}: {s} stages, extrapolation weights {[str(x) for x in w]}; classical order exactly {p} '
      f'(order {p + 1}: {rep[p + 1][1]} of {rep[p + 1][0]} hold); depth {max(levels(s, A)) + 1}')

# --- 2. truncate and solve for b
drop = chains[-1][-1]
keep = [i for i in range(s) if i != drop]
newidx = {old: k for k, old in enumerate(keep)}
A2 = {}
for i in keep:
    row = A.get(i, {})
    assert drop not in row
    if row:
        A2[newidx[i]] = {newidx[j]: v for j, v in row.items()}
s2 = len(keep)
q = p - 1
W = Weights(s2, A2)
uniq_at = None
for qq in range(1, q + 1):
    rows = [W.G(t) for n in range(1, qq + 1) for t in T[n]]
    rhs = [Fr(1, gamma(t)) for n in range(1, qq + 1) for t in T[n]]
    rank, cons, sol = solve_exact(rows, rhs)
    print(f'  truncated ({s2} stages): conditions of order <= {qq}: {len(rows)} equations, rank {rank} of {s2} '
          f'unknowns, consistent {cons}')
    if not cons:
        break
    if sol is not None and uniq_at is None:
        uniq_at = qq
print('  b unique from order', uniq_at)
assert cons and sol is not None, 'no unique solution'
b2 = sol
if LIGHT:
    rep2 = order_report(s2, A2, b2, T, q)
    tv = sum((x * y for x, y in zip(b2, Weights(s2, A2).G(tall))), Fr(0))
    rep2[q + 1] = (1, 1 if tv * gamma(tall) == 1 else 0)     # only the tall tree is tested at order q+1
    print(f'  LIGHT: at order {q + 1} only the tall tree is tested (b A^{q - 1} c = {tv})')
else:
    rep2 = order_report(s2, A2, b2, T, q + 1)
okall = all(rep2[n][0] == rep2[n][1] for n in range(1, q + 1))
print(f'  verification by substitution: all trees of order <= {q} hold: {okall}; order {q + 1}: '
      f'{rep2[q + 1][0] - rep2[q + 1][1]} of {rep2[q + 1][0]} fail')
assert okall and rep2[q + 1][1] < rep2[q + 1][0]
lev = levels(s2, A2); depth = max(lev) + 1
P = ceil(Fr(R + 1, 2))
step = edf_schedule(s2, A2, q, P)
assert step is not None
width = check_schedule(s2, A2, step, q, P)
print(f'  depth {depth}, level sizes {[lev.count(k) for k in range(depth)]}; own EDF schedule widths {width} '
      f'(<= {P} processors); counting bound {counting_bound(s2, q)}')
assert depth == q
# weights by chain (new numbering), for inspection
for n, ids in zip(ns, chains):
    print(f'  chain n={n}: b =', [str(b2[newidx[i]]) for i in ids if i in newidx], '; GBS b =',
          [str(b[i]) for i in ids])
print('  b_1 =', b2[0], '(GBS:', b[0], ')')
if stored:
    s3, A3, b3, _ = read_tableau(stored)
    same = (s3 == s2 and A3 == A2 and b3 == b2)
    print('  identical (entry by entry, same stage order) to', stored, ':', same)
    assert same
name = f"methods/s{s2}_p{q}_d{q}_truncgbs{''.join(str(n) for n in ns)}_own.txt"
try:
    write_tableau(name, s2, A2, b2, [
        f'explicit RK, {s2} stages, classical order exactly {q} (all trees of order <= {q} hold exactly; ' +
        (f'the tall tree of order {q + 1} fails' if LIGHT else
         f'{rep2[q + 1][0] - rep2[q + 1][1]} of {rep2[q + 1][0]} of order {q + 1} fail') + f'), depth {q}',
        f'GBS{tuple(ns)} (explicit midpoint, Euler start, no smoothing) with the last stage of the n={2 * R} chain '
        f'removed; b = unique exact solution of the order <= {q} conditions',
        f'own EDF schedule, steps by stage {step}, widths {width}, {max(width)} processors',
        'source: realization/parallel/truncgbs_check/build_truncgbs.py; residual 0 (exact rationals)'])
    print('  wrote', name)
except FileExistsError:
    print('  (not overwritten:', name, ')')
print(f'time {time.time() - t0:.1f} s')
