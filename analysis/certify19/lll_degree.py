"""C4 probe: is an entry algebraic of low degree d over K? (certifier, 2026-12-04)

For a value v (known to ~1500 digits), look for an integer relation among the 8(d+1) numbers
v^k * beta_m (k = 0..d, beta = 1, s, s^2, s^3, t, s t, s^2 t, s^3 t), i.e. a polynomial of degree <= d over K
vanishing at v, by LLL (python-flint fmpz_mat.lll) on the lattice [I | round(10^D x)].
A relation is reported if the reduced vector has small coefficients (<= 10^(D/n - 20) digits) and the
relation residual is < 10^-(D - 100). Failure means: no such relation with coefficients below the bound.
Usage: python lll_degree.py POINT ENTRY(e.g. a6,5 | c7) DMAX [--dps 1500]
"""
import argparse
import sys

import mpmath as mp
from flint import fmpz_mat

S = 19
IL = [(i, j) for i in range(S) for j in range(i)]
IDX = {ij: k for k, ij in enumerate(IL)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("point")
    ap.add_argument("entry")
    ap.add_argument("dmax", type=int)
    ap.add_argument("--dps", type=int, default=1500)
    args = ap.parse_args()
    mp.mp.dps = args.dps
    x = [mp.mpf(l.split()[0]) for l in open(args.point) if l.strip() and not l.startswith("#")]
    if args.entry.startswith("c"):
        i = int(args.entry[1:]) - 1
        v = sum(x[IDX[(i, j)]] for j in range(i))
    else:
        i, j = (int(t) - 1 for t in args.entry[1:].split(","))
        v = x[IDX[(i, j)]]
    s = mp.sqrt((15 + 2 * mp.sqrt(15)) / 33)
    t = mp.sqrt((15 - 2 * mp.sqrt(15)) / 33)
    beta = [mp.mpf(1), s, s ** 2, s ** 3, t, s * t, s ** 2 * t, s ** 3 * t]
    D = args.dps - 50
    for d in range(1, args.dmax + 1):
        nums = [v ** k * bm for k in range(d + 1) for bm in beta]
        n = len(nums)
        scale = mp.mpf(10) ** D
        rows = []
        for a in range(n):
            r = [0] * (n + 1)
            r[a] = 1
            r[n] = int(mp.nint(nums[a] * scale))
            rows.append(r)
        L = fmpz_mat(rows).lll()
        best = None
        for r in range(n):
            coef = [int(L[r, k]) for k in range(n)]
            if all(cf == 0 for cf in coef):
                continue
            res = abs(mp.fsum(cf * nm for cf, nm in zip(coef, nums)))
            size = max(len(str(abs(cf))) for cf in coef)
            if best is None or size < best[0]:
                best = (size, res, coef)
        size, res, coef = best
        ok = res < mp.mpf(10) ** (-(D - 100)) and size < D / n - 20
        lead = [coef[d * 8 + m] for m in range(8)]
        print(f"{args.entry} degree <= {d}: shortest relation coefficient size {size} digits, residual "
              f"{mp.nstr(res, 3)}; {'RELATION FOUND' if ok and any(lead) else 'no relation'} "
              f"(bound {int(D / n) - 20} digits)", flush=True)
        if ok and any(lead):
            break


if __name__ == "__main__":
    main()
