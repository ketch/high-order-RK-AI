"""Own span-closure order test (Zhang's idea; algorithm as described in
realization/checks/tools/spancheck/NOTES.md, Section 1; code written independently here).

All rooted-tree order conditions through order P of a tableau (A, b), with c = A1 (autonomous form),
are tested modulo a prime p > P, without enumerating trees.

Joint vector of a tree t: J(t) = (u(t), e(t) x^{gr t}), u(leaf) = 1, u([t1..tm]) = o_i (A u(t_i)),
e(t) = |t|/gamma(t).  Extension E(v, f) = (A v, I f) with I x^k = x^{k+1}/(k+1); product
M((v,f),(w,h)) = (v o w, f h); functional l(v, f) = b.v - int_0^1 f.  Candidates are processed in
order of nondecreasing grade; a candidate is retained iff it enlarges the span of the retained ones;
each retained candidate schedules its extension and its products with all retained nonleaf
candidates (itself included).  If l vanishes on all retained candidates of grade <= P-1, every tree of
order <= P satisfies its condition (over F_p).  Since every candidate here carries a single monomial
x^g in its polynomial part, a candidate is stored as (u, g, e).

The span computations of one grade are done in one batch: within a grade the order of processing
does not matter, because products and extensions of a grade-g candidate have grade >= g+1.

Usage: python3 spanclose.py TABLEAU P PRIME [perturb|perturb_last]
TABLEAU: lines 'a i j value' and 'b j value' (one-based; value an integer, p/q, or a decimal);
optionally gzipped.  'perturb' adds 1 to a_{200,100} and subtracts 1 from a_{200,1} (row sum kept);
'perturb_last' adds 1 to a_{s,2} and subtracts 1 from a_{s,1} in the last row s (row sum kept).
Copied from ../../cgpt_order60_b/code/spanclose.py (check B, order 60); only the option perturb_last is new.
"""
import gzip
import sys
import time

import numpy as np
from flint import nmod_mat

T0 = time.time()


def log(*a):
    print('[%7.1fs]' % (time.time() - T0), *a, flush=True)


def residue(s, p):
    s = s.strip()
    if '/' in s:
        a, b = s.split('/')
        return int(a) % p * pow(int(b) % p, -1, p) % p
    if '.' in s or 'e' in s.lower():
        raise ValueError('decimal input is not exact: ' + s[:30])
    return int(s) % p


def load(path, p):
    op = gzip.open if path.endswith('.gz') else open
    A, b = {}, {}
    n = 0
    with op(path, 'rt') as fh:
        for line in fh:
            if line.startswith('#') or not line.strip():
                continue
            t = line.split()
            if t[0] == 'a':
                i, j = int(t[1]) - 1, int(t[2]) - 1
                A[(i, j)] = residue(t[3], p)
                n = max(n, i + 1, j + 1)
            elif t[0] == 'b':
                j = int(t[1]) - 1
                b[j] = residue(t[2], p)
                n = max(n, j + 1)
            else:
                raise ValueError(line[:40])
    M = np.zeros((n, n), dtype=np.int64)
    for (i, j), v in A.items():
        M[i, j] = v
    bv = np.zeros(n, dtype=np.int64)
    for j, v in b.items():
        bv[j] = v
    return M, bv


def matvec(A, v, p):
    # entries < p < 2^31: products < 2^62; reduce each product before summing
    return ((A * v[None, :]) % p).sum(axis=1) % p


def check(A, b, P, p, maxcand=None):
    s = A.shape[0]
    W = s + P
    inv = [0] + [pow(k, -1, p) for k in range(1, P + 2)]
    lab = {}

    def joint(u, g, e):
        v = np.zeros(W, dtype=np.int64)
        v[:s] = u
        v[s + g] = e
        return v

    def ell(u, g, e):
        return (int((b * u % p).sum() % p) - e * inv[g + 1]) % p

    # candidates by grade: lists of (u, e, tree)
    sched = {g: [] for g in range(P)}
    sched[0].append((np.ones(s, dtype=np.int64), 1, '*'))
    retained = []          # (u, g, e, tree), nonleaf ones are used for products
    basis = None           # nmod_mat in rref
    rank = 0
    ncand = 0
    for g in range(P):
        cands = sched.pop(g)
        if not cands:
            continue
        ncand += len(cands)
        # condition test on every candidate of this grade (the test needs only the retained ones)
        for u, e, tr in cands:
            val = ell(u, g, e)
            if val != 0:
                return dict(ok=False, order=g + 1, tree=tr, residual=val, rank=rank, ncand=ncand)
        rows = [joint(u, g, e).tolist() for u, e, tr in cands]
        if basis is None:
            stack = rows
            r0 = 0
        else:
            stack = basis.tolist() + rows
            r0 = basis.nrows()
        M = nmod_mat(stack, p).transpose()        # W x (r0 + n)
        R, rk = M.rref()
        piv = []
        col = 0
        for i in range(rk):
            while int(R[i, col]) == 0:
                col += 1
            piv.append(col)
            col += 1
        assert piv[:r0] == list(range(r0))
        new = [c - r0 for c in piv[r0:]]
        if new:
            sel = (basis.tolist() if basis is not None else []) + [rows[i] for i in new]
            basis, rank = nmod_mat(sel, p).rref()
            basis = nmod_mat(basis.tolist()[:rank], p)
            assert rank == r0 + len(new)
        newret = []
        for i in new:
            u, e, tr = cands[i]
            newret.append((u, g, e, tr))
            if g + 1 <= P - 1:
                sched[g + 1].append((matvec(A, u, p), e * inv[g + 1] % p, '[' + tr + ']'))
        old_nonleaf = [c for c in retained if c[1] >= 1]
        new_nonleaf = [c for c in newret if c[1] >= 1]
        for i, (u, gu, eu, tu) in enumerate(new_nonleaf):
            for (w, gw, ew, tw) in old_nonleaf + new_nonleaf[:i + 1]:
                gg = gu + gw
                if gg <= P - 1:
                    sched[gg].append((u * w % p, eu * ew % p, tu + '.' + tw))
        retained.extend(newret)
        log(f'grade {g}: {len(cands)} candidates, {len(new)} retained, rank {rank}')
    return dict(ok=True, order=P, rank=rank, ncand=ncand, retained=len(retained))


if __name__ == '__main__':
    path, P, p = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    assert p > P and all(p % q for q in range(2, int(p ** 0.5) + 1)), 'need a prime p > P'
    A, b = load(path, p)
    log('loaded', path, 'stages', A.shape[0], 'prime', p)
    if len(sys.argv) > 4 and sys.argv[4] == 'perturb':
        A[199, 99] = (A[199, 99] + 1) % p
        A[199, 0] = (A[199, 0] - 1) % p
        log('perturbed a(200,100) += 1, a(200,1) -= 1 (row sum kept)')
    if len(sys.argv) > 4 and sys.argv[4] == 'perturb_last':
        n = A.shape[0]
        A[n - 1, 1] = (A[n - 1, 1] + 1) % p
        A[n - 1, 0] = (A[n - 1, 0] - 1) % p
        log(f'perturbed a({n},2) += 1, a({n},1) -= 1 (row sum kept)')
    assert not np.any(np.triu(A) % p), 'not strictly lower triangular'
    res = check(A, b, P, p)
    if res['ok']:
        log(f'RESULT: all conditions through order {P} hold modulo {p} [M]; final rank {res["rank"]}, '
            f'{res["ncand"]} candidates, {res["retained"]} retained')
    else:
        log(f'RESULT: first failing order {res["order"]} modulo {p}; failing tree {res["tree"]}; '
            f'residual {res["residual"]}; rank {res["rank"]}, {res["ncand"]} candidates')
