"""Odd-step midpoint extrapolation, built from its closed form and verified in exact integer arithmetic.
Method (R >= 2, order p = 2R-1, depth p): for each odd n = 1, 3, ..., 2R-1 the explicit midpoint rule (Euler start, no
smoothing) with n steps of size H = 1/n: y_1 = y0 + H f(y0), y_(k+1) = y_(k-1) + 2H f(y_k); its stages are y_1..y_(n-1)
(none for n = 1). Output: sum_n w_n y_n with the h^2-extrapolation (Aitken-Neville) weights w_n = prod_(m != n)
n^2/(n^2 - m^2). As a tableau: b(stage 1) = sum_n w_n/n, b(y_(2k) of chain n) = 2 w_n/n, other b = 0.
Usage: python3 verify_odd.py R [OUTDIR]
Verification: with L = lcm of the step numbers, Psi(t) = L^(|t|-1) Phi(t) is an integer vector, and the order
condition gamma(t) b.Phi(t) = 1 becomes gamma(t) (D b).Psi(t) = D L^(|t|-1) with D a common denominator of b: checked
for every rooted tree with |t| <= p (Python integers, no rounding). Also: levels, McNaughton schedule, and the tall
tree of order p+1 (b A^p 1 = 0, so the order is exactly p)."""
import sys, os, time, math
from fractions import Fraction as Fr
import skel

R = int(sys.argv[1]); outdir = sys.argv[2] if len(sys.argv) > 2 else None
p = 2 * R - 1
t0 = time.time()
ns = list(range(1, 2 * R, 2))
w = {}
for n in ns:
    w[n] = Fr(1)
    for m in ns:
        if m != n:
            w[n] *= Fr(n * n, n * n - m * m)
assert sum(w.values()) == 1
chains = [('mid', Fr(1, n), n - 1) for n in ns if n > 1]
A, where = skel.build_A(chains)
s = len(A)
b = [Fr(0)] * s
b[0] = sum(w[n] / n for n in ns)
for i, (ci, j) in enumerate(where):
    if ci >= 0 and j % 2 == 0:
        n = ns[ci + 1]
        b[i] = 2 * w[n] / n
# integer forms
L = 1
for n in ns:
    L = L * n // math.gcd(L, n)
Aint = [[int(A[i][j] * L) for j in range(s)] for i in range(s)]
assert all(Fr(Aint[i][j], L) == A[i][j] for i in range(s) for j in range(s))
rows = [[(j, Aint[i][j]) for j in range(i) if Aint[i][j]] for i in range(s)]
D = 1
for x in b:
    D = D * x.denominator // math.gcd(D, x.denominator)
bint = [int(x * D) for x in b]
nzb = [(i, bint[i]) for i in range(s) if bint[i]]
print(f'R={R} p={p}: {s} stages, L={L}, D={D}', flush=True)
# trees generated on the fly (same generator as skel.trees_upto, but without storing all Phi at once is not needed)
T = skel.trees_upto(p)
print(f'{len(T)} trees of order <= {p} ({time.time() - t0:.1f} s)', flush=True)
APsi = [None] * len(T)
bad = 0
count = {}
for t, (o, ch, g) in enumerate(T):
    v = [1] * s
    for c in ch:
        av = APsi[c]
        v = [x * y for x, y in zip(v, av)]
    lhs = g * sum(bi * v[i] for i, bi in nzb)
    rhs = D * L ** (o - 1)
    ok = lhs == rhs
    bad += not ok
    tot, nb = count.get(o, (0, 0)); count[o] = (tot + 1, nb + (not ok))
    if o < p:  # A Psi needed only for trees that can be children of trees of order <= p
        APsi[t] = [sum(a * v[j] for j, a in rows[i]) for i in range(s)]
print('order: (trees, violated):', count, flush=True)
print(f'all {len(T)} trees of order <= {p} hold exactly: {bad == 0} ({time.time() - t0:.1f} s)')
lev = skel.levels(A)
depth = max(lev) + 1
sizes = [lev.count(k) for k in range(depth)]
steps, nproc = skel.mcnaughton(chains, p)
assert skel.check_schedule(A, steps)
widths = [steps.count(k) for k in range(p)]
# tall tree of order p+1: b A^p 1
v = [Fr(1)] * s
for _ in range(p):
    v = [sum((A[i][j] * v[j] for j in range(i)), Fr(0)) for i in range(s)]
tall = sum(bi * vi for bi, vi in zip(b, v))
print(f'depth {depth}, level sizes {sizes}; schedule widths {widths}: {nproc} processors; '
      f'b A^{p} 1 = {tall} (the order-{p + 1} tall-tree condition needs 1/{p + 1}!, so the order is exactly {p})')
if outdir and bad == 0:
    path = os.path.join(outdir, f's{s}_p{p}_d{depth}_oddgbs{"_".join(str(n) for n in ns[1:])}_exact.txt')
    hdr = [f'{s} stages, classical order {p} (exact rational; all {len(T)} trees of order <= {p} hold exactly, '
           f'verified in integer arithmetic; b A^{p} 1 = 0 so order {p + 1} fails)',
           f'source: realization/parallel/extrap_picard/verify_odd.py {R}: odd-step midpoint extrapolation, explicit midpoint '
           f'chains with n = {", ".join(str(n) for n in ns)} steps of size 1/n (Euler start, no smoothing), '
           f'Aitken-Neville h^2 weights on y_n',
           'residual: 0 (exact)',
           f'depth {depth}, level sizes {sizes}',
           f'schedule in {p} steps on {nproc} processors (McNaughton wrap-around), step of each stage 1..{s}: '
           + ' '.join(str(x) for x in steps)]
    skel.write_method(path, A, b, hdr)
    print('wrote', path)
