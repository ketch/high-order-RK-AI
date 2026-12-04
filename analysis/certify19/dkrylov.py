"""C3: D-side 'Krylov' spaces at a refined point (certifier, 2026-12-04).
Row vectors of level m: d_{m-1} (Stepanov's d_n, level n+1), and zeta o c, zeta A for zeta of level m-1.
Order conditions pair a level-m row vector with column vectors Phi(v) of order <= 11 - m. Reports, for each
level m, the number of generated vectors, the rank of level m and the cumulative rank, and which d_n lie in
the span of the lower-level vectors (Stepanov's relations (5.7)-(5.9)).
Usage: python dkrylov.py POINT [--dps 50] [--mmax 9]"""
import argparse, sys
import mpmath as mp
sys.path.insert(0, __file__.rsplit("/", 1)[0] if "/" in __file__ else ".")
from spaces import load, S

def rank(vs, tol):
    if not vs: return 0
    sv = mp.svd_r(mp.matrix(vs), compute_uv=False)
    big = max(sv)
    return sum(1 for v in sv if v > tol * max(big, 1))

ap = argparse.ArgumentParser(); ap.add_argument("point"); ap.add_argument("--dps", type=int, default=50)
ap.add_argument("--mmax", type=int, default=9); args = ap.parse_args()
mp.mp.dps = args.dps; tol = mp.mpf(10) ** (-(args.dps // 2))
A, b = load(args.point); c = [sum(r) for r in A]
d = {n: [sum(b[i] * c[i] ** n * A[i][j] for i in range(j + 1, S)) - b[j] * (1 - c[j] ** (n + 1)) / (n + 1) for j in range(S)] for n in range(0, 11)}
rA = lambda z: [sum(z[i] * A[i][j] for i in range(j + 1, S)) for j in range(S)]
rc = lambda z: [z[j] * c[j] for j in range(S)]
L = {1: []}
cum = []
for m in range(2, args.mmax + 1):
    gen = [rA(z) for z in L[m - 1]] + [rc(z) for z in L[m - 1]]
    # keep a basis of level m-1 products only (prune by rank to limit growth)
    basis = []
    for z in gen:
        if rank(basis + [z], tol) > len(basis): basis.append(z)
    rel = rank(cum + basis + [d[m - 1]], tol) == rank(cum + basis, tol)
    lev = basis + ([d[m - 1]] if rank(basis + [d[m - 1]], tol) > len(basis) else [])
    L[m] = lev
    r_before = rank(cum, tol)
    cum = cum + lev
    print(f"level {m}: {len(gen)} products, rank of level {len(lev)}, cumulative {rank(cum, tol)}; d_{m-1} in span(lower levels and products): {rel}", flush=True)
