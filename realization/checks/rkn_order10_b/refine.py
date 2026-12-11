"""Checker B: Gauss-Newton refinement of a stored RKN method on ALL order conditions (own trees from rknlib.py),
in the full variables x = (a_ij (i > j), c_i, d_i, b_i), with gmpy2 mpfr arithmetic at high precision.

Parametrization: the Jacobian at the start point is factored by column-pivoted Householder QR; its numerical rank r
is read off the gap in |R_kk|; the variables of the first r pivot columns are the unknowns, the other n - r are kept
fixed at their start values (or at prescribed shifted values, option --shift). Each step solves the overdetermined
linear least-squares problem J_r dx = -r by Householder QR (full column rank at a smooth point), so convergence is
quadratic if the solution set is smooth of dimension n - r near the point.  Jacobian by forward differentiation
of the stage weights (exact derivatives, no differencing).

Usage: python3 refine.py method.txt p bits mode [--shift eps] [--iters k] [--out file]
  mode: 'file'   start from the stored values
        'round16' start from the stored values rounded to 16 significant digits
        'pert8'  start from the stored values plus random relative perturbations of size 1e-8 (seed 1)
"""
import sys
import random
import numpy as np
import gmpy2
from gmpy2 import mpfr
from fractions import Fraction
from rknlib import read, conditions, weight

args = sys.argv[1:]
fn, p, bits, mode = args[0], int(args[1]), int(args[2]), args[3]
shift = float(args[args.index('--shift') + 1]) if '--shift' in args else 0.0
iters = int(args[args.index('--iters') + 1]) if '--iters' in args else 12
outfn = args[args.index('--out') + 1] if '--out' in args else None
fixspec = args[args.index('--fix') + 1] if '--fix' in args else ''
rank_override = int(args[args.index('--rank') + 1]) if '--rank' in args else None
shift_seed = int(args[args.index('--seed') + 1]) if '--seed' in args else 0
gmpy2.get_context().precision = bits
ZERO, ONE = mpfr(0), mpfr(1)

A0, c0, d0, b0 = read(fn)
s = len(c0)
conds = conditions(p)
m = len(conds)
# variable layout
aidx = [(i, j) for i in range(s) for j in range(i)]
names = [f'a{i+1},{j+1}' for (i, j) in aidx] + [f'c{i+1}' for i in range(s)] + [f'd{i+1}' for i in range(s)] + \
        [f'b{i+1}' for i in range(s)]
n = len(names)
NA = len(aidx)
IC, ID, IB = NA, NA + s, NA + 2 * s


def fr2mp(q):
    return mpfr(q.numerator) / mpfr(q.denominator)


x0 = [fr2mp(A0[i][j]) for (i, j) in aidx] + [fr2mp(v) for v in c0] + [fr2mp(v) for v in d0] + [fr2mp(v) for v in b0]
x0 = np.array(x0, dtype=object)
exact = np.array([fr2mp(ex) for (_, _, ex) in conds], dtype=object)


def unpack(x):
    A = np.full((s, s), ZERO, dtype=object)
    for k, (i, j) in enumerate(aidx):
        A[i, j] = x[k]
    return A, x[IC:IC + s], x[ID:ID + s], x[IB:IB + s]


def eval_rJ(x, want_J=True):
    A, c, d, b = unpack(x)
    cache = {}

    def phi(t):
        if t in cache:
            return cache[t]
        k, kids = t
        val = np.array([ci ** k if k > 0 else ONE for ci in c], dtype=object)
        G = np.full((s, n), ZERO, dtype=object) if want_J else None
        if want_J and k > 0:
            for i in range(s):
                G[i, IC + i] = k * c[i] ** (k - 1)
        for u in kids:
            pu, Gu = phi(u)
            g = A.dot(pu)
            if want_J:
                Gg = A.dot(Gu)
                for kk, (i, j) in enumerate(aidx):
                    Gg[i, kk] += pu[j]
                G = G * g[:, None] + Gg * val[:, None]
            val = val * g
        cache[t] = (val, G)
        return cache[t]

    r = np.full(m, ZERO, dtype=object)
    J = np.full((m, n), ZERO, dtype=object) if want_J else None
    for q, (t, kind, ex) in enumerate(conds):
        val, G = phi(t)
        w = d if kind == 'd' else b
        r[q] = w.dot(val) - exact[q]
        if want_J:
            J[q, :] = w.dot(G)
            off = ID if kind == 'd' else IB
            for i in range(s):
                J[q, off + i] += val[i]
    return r, J


def householder_qr(M, pivot):
    """Householder QR of M (m x k object array). Returns (R diag list, perm, vs, betas, R). With pivot=True: column
    pivoting by largest remaining column norm."""
    M = M.copy()
    mm, kk = M.shape
    perm = list(range(kk))
    vs, betas = [], []
    for col in range(min(mm, kk)):
        if pivot:
            norms = [sum(M[i, j] ** 2 for i in range(col, mm)) for j in range(col, kk)]
            jbest = col + max(range(len(norms)), key=lambda t: norms[t])
            if jbest != col:
                M[:, [col, jbest]] = M[:, [jbest, col]]
                perm[col], perm[jbest] = perm[jbest], perm[col]
        xcol = M[col:, col].copy()
        nx = gmpy2.sqrt(sum(v * v for v in xcol))
        if nx == 0:
            vs.append(None); betas.append(ZERO)
            continue
        alpha = -nx if xcol[0] >= 0 else nx
        v = xcol.copy()
        v[0] = v[0] - alpha
        vnorm2 = sum(t * t for t in v)
        beta = 2 / vnorm2
        # apply H = I - beta v v^T to trailing block
        sub = M[col:, col:]
        wv = v.dot(sub)
        M[col:, col:] = sub - beta * np.outer(v, wv)
        vs.append(v); betas.append(beta)
    return M, perm, vs, betas


def apply_qt(vs, betas, rvec):
    r = rvec.copy()
    for col, (v, beta) in enumerate(zip(vs, betas)):
        if v is None:
            continue
        r[col:] = r[col:] - beta * v * v.dot(r[col:])
    return r


def solve_ls(Jr, r):
    R, _, vs, betas = householder_qr(Jr, pivot=False)
    k = Jr.shape[1]
    qtr = apply_qt(vs, betas, -r)
    dx = np.full(k, ZERO, dtype=object)
    for i in range(k - 1, -1, -1):
        dx[i] = (qtr[i] - R[i, i + 1:k].dot(dx[i + 1:k])) / R[i, i]
    return dx, R


def nrm(v):
    return max(abs(t) for t in v)


def fmt(v):
    return f'{mpfr(v):.2e}' if v != 0 else '0'


# start point
x = x0.copy()
if mode == 'round16':
    x = np.array([mpfr(float(t)) for t in x], dtype=object)
elif mode == 'pert8':
    rng = random.Random(1)
    x = np.array([t * (1 + mpfr(rng.uniform(-1, 1)) * mpfr('1e-8')) + mpfr(rng.uniform(-1, 1)) * mpfr('1e-10') for t in x],
                 dtype=object)
elif mode != 'file':
    raise SystemExit('bad mode')

fixed_names = []
for item in [t for t in fixspec.split(',') if t]:
    nm, val = item.split('=')
    k = names.index(nm)
    x[k] = mpfr(val)
    fixed_names.append(nm)
fixed_idx = [names.index(nm) for nm in fixed_names]
cols = [k for k in range(n) if k not in fixed_idx]
print(f'# {fn}: s = {s}, order p = {p}, {m} conditions, {n} variables, {bits} bits, start {mode}, shift {shift}')
print(f'# variables fixed by --fix: {fixed_names} -> {len(cols)} variables left')
r, J = eval_rJ(x)
print(f'start: max|r| = {fmt(nrm(r))}, max|x - x_file| = {fmt(nrm(x - x0))}')
Rfull, perm, _, _ = householder_qr(J[:, cols], pivot=True)
perm = [cols[k] for k in perm]
nc = len(cols)
diag = [abs(Rfull[k, k]) for k in range(nc)]
print('pivoted-QR |R_kk| (in pivot order):')
print('  ' + ' '.join(fmt(t) for t in diag))
# rank: largest gap in log10 |R_kk| among k where |R_kk| < 1e-3 |R_11| is allowed
logs = [float(gmpy2.log10(t)) if t > 0 else -9999.0 for t in diag]
gaps = [(logs[k] - logs[k + 1], k + 1) for k in range(nc - 1)]
gap, rank = max(gaps)
print(f'numerical rank r = {rank} (gap of {gap:.1f} decades between |R_kk| {fmt(diag[rank-1])} and {fmt(diag[rank])}); '
      f'dimension estimate (variables left) - r = {nc - rank}')
if rank_override is not None:
    rank = rank_override
    print(f'rank overridden: r = {rank}')
free = sorted(perm[rank:])
unk = sorted(perm[:rank])
print('variables kept fixed (pivot order beyond r):', ' '.join(names[k] for k in free))
if shift != 0.0:
    rng2 = random.Random(shift_seed)
    for k in free:
        x[k] = x[k] + mpfr(shift) * (mpfr(rng2.uniform(0.5, 1.0)) if shift_seed else 1)
    print(f'fixed variables shifted by {shift}' + (f' x U(0.5, 1) (seed {shift_seed})' if shift_seed else ''))
x_start = x.copy()
hist = []
for it in range(iters):
    r, J = eval_rJ(x)
    rn = nrm(r)
    dx, R = solve_ls(J[:, unk], r)
    for kk, k in enumerate(unk):
        x[k] = x[k] + dx[kk]
    hist.append((rn, nrm(dx)))
    print(f'iter {it}: max|r| = {fmt(rn)}, max|dx| = {fmt(nrm(dx))}, min|R_kk| of J_r = {fmt(min(abs(R[k, k]) for k in range(rank)))}')
    sys.stdout.flush()
    if rn < mpfr(2) ** (-bits + 40):
        break
r, J = eval_rJ(x)
print(f'final: max|r| = {fmt(nrm(r))}; max|x_final - x_start| = {fmt(nrm(x - x_start))}; '
      f'max|x_final - x_file| = {fmt(nrm(x - x0))}')
Rf, permf, _, _ = householder_qr(J[:, cols], pivot=True)
diagf = [abs(Rf[k, k]) for k in range(nc)]
print('pivoted-QR |R_kk| at the final point (variables left after --fix):')
print('  ' + ' '.join(fmt(t) for t in diagf))
logsf = [float(gmpy2.log10(t)) if t > 0 else -9999.0 for t in diagf]
gapf, rankf = max((logsf[k] - logsf[k + 1], k + 1) for k in range(nc - 1))
print(f'final numerical rank {rankf} (gap {gapf:.1f} decades), kernel dimension {nc - rankf}')
# kernel vectors from the pivoted QR: v = [-R11^{-1} R12 e_k ; e_k]
R11 = Rf[:rankf, :rankf]
kernel = []
for kk in range(rankf, nc):
    rhs = -Rf[:rankf, kk]
    z = np.full(rankf, ZERO, dtype=object)
    for i in range(rankf - 1, -1, -1):
        z[i] = (rhs[i] - R11[i, i + 1:rankf].dot(z[i + 1:rankf])) / R11[i, i]
    v = {cols[permf[i]]: z[i] for i in range(rankf)}
    v[cols[permf[kk]]] = ONE
    top = sorted(v.items(), key=lambda t: -abs(t[1]))[:8]
    print(f'  kernel vector for {names[cols[permf[kk]]]}: ' + ', '.join(f'{names[k]} {float(val):+.3f}' for k, val in top))
    kv = np.full(n, ZERO, dtype=object)
    for k, val in v.items():
        kv[k] = val
    kernel.append(kv)
# distance from the start point to the solution set, to first order: the part of x_start - x_final orthogonal to the
# tangent space x_final + span(kernel) (Gram-Schmidt on the kernel vectors)
basis = []
for kv in kernel:
    w = kv.copy()
    for q in basis:
        w = w - q * q.dot(w)
    nw = gmpy2.sqrt(w.dot(w))
    basis.append(w / nw)
dlt = x_start - x
for q in basis:
    dlt = dlt - q * q.dot(dlt)
print(f'distance from the start point to the solution set (component orthogonal to the tangent space): '
      f'2-norm {fmt(gmpy2.sqrt(dlt.dot(dlt)))}, max {fmt(nrm(dlt))}  (max|x_start - x_final| = {fmt(nrm(x_start - x))})')
# a few interesting values
A, c, d, b = unpack(x)
print('c =', ' '.join(f'{float(t):.10f}' for t in c))
print('d_2 =', fmt(d[1]), ' c_1 =', fmt(c[0]), ' c_s - 1 =', fmt(c[-1] - 1), ' b_s =', fmt(b[-1]))
if outfn:
    with open(outfn, 'w') as fo:
        fo.write(f'# refined by checks/rkn_order10_b/refine.py from {fn} ({mode}, shift {shift}), {bits} bits; '
                 f'max order-{p} residual {fmt(nrm(r))}\n')
        for k, (i, j) in enumerate(aidx):
            fo.write(f'a {i+1} {j+1} {x[k]:.100e}\n')
        for i in range(s):
            fo.write(f'c {i+1} {c[i]:.100e}\n')
        for i in range(s):
            fo.write(f'd {i+1} {d[i]:.100e}\n')
        for i in range(s):
            fo.write(f'b {i+1} {b[i]:.100e}\n')
