"""Exact test of the structure of Gragg's expansion for the explicit midpoint rule with
Euler start and no smoothing (check A of extrap_picard, 2026-12-11).

For n steps of size H/n from y0 (y_1 = y0 + (H/n) f(y0), y_(k+1) = y_(k-1) + 2 (H/n) f(y_k)),
the B-series coefficient (elementary weight) of y_n on tree t is Phi_n(t). With
Z_k(t) = n^|t| Y_k(t) the recurrence is integer:
    Z_0 = 0, Z_1(t) = [t = single node], Z_(k+1)(t) = Z_(k-1)(t) + 2 prod_children Z_k(child),
and Phi_n(t) = Z_n(t) / n^|t|.

Claims tested, for every tree t of order q <= QMAX, with x = 1/n^2 and E_n(t) = Phi_n(t) - 1/gamma(t):
  (odd)  on odd n, E_n(t) = P_t^odd(x), one polynomial for all odd n, deg <= floor(q/2), P(0) = 0;
  (even) on even n, E_n(t) = P_t^even(x), deg <= floor((q-1)/2), P(0) = 0.
The polynomial is fitted (with a free constant term) through the first deg+1 sample values and
must reproduce all other samples (q+3 samples per parity, n up to about 2q+6) and have constant
term 0. Also reported: the largest degree actually reached at each order (HNW: the odd-index
coefficients do not vanish at x0, which shows as degree floor(q/2) at even q), and whether the
odd and even polynomials differ.

Usage: python3 expansion.py QMAX [lowdeg|mixed]   (the optional argument runs a negative control,
which must report failures)
"""
import sys
from fractions import Fraction
from math import prod
import rtrees as R


def chain_weights(n, ntrees, order_of):
    """Return Z_n(t) for all trees ids < ntrees (integers)."""
    zprev = [0] * ntrees                    # Z_0
    zcur = [1 if i == 0 else 0 for i in range(ntrees)]   # Z_1
    for _ in range(1, n):
        znew = [0] * ntrees
        for i in range(ntrees):
            ch = R.TREES[i]
            znew[i] = zprev[i] + 2 * prod(zcur[c] for c in ch)
        zprev, zcur = zcur, znew
    return zcur


def fit_check(ns, vals, deg):
    """Fit polynomial of degree deg in x = 1/n^2 through first deg+1 points (Lagrange);
    return (constant term, all other points match, coefficient list)."""
    xs = [Fraction(1, n * n) for n in ns]
    pts = list(zip(xs[: deg + 1], vals[: deg + 1]))

    def P(x):
        s = Fraction(0)
        for i, (xi, yi) in enumerate(pts):
            term = yi
            for j, (xj, _) in enumerate(pts):
                if j != i:
                    term *= (x - xj) / (xi - xj)
            s += term
        return s
    ok = all(P(x) == v for x, v in zip(xs[deg + 1:], vals[deg + 1:]))
    # coefficients via solving Vandermonde (for degree detection)
    m = deg + 1
    M = [[xs[i] ** k for k in range(m)] + [vals[i]] for i in range(m)]
    for c in range(m):
        piv = next(r for r in range(c, m) if M[r][c] != 0)
        M[c], M[piv] = M[piv], M[c]
        pv = M[c][c]
        M[c] = [v / pv for v in M[c]]
        for r in range(m):
            if r != c and M[r][c] != 0:
                f = M[r][c]
                M[r] = [a - f * b for a, b in zip(M[r], M[c])]
    coef = [M[k][m] for k in range(m)]
    return coef[0], ok, coef


def main(QMAX, control=None):
    R.build(QMAX)
    ntrees = len(R.TREES)
    npts = QMAX + 3
    odd_ns = [2 * k + 1 for k in range(npts)]
    even_ns = [2 * k + 2 for k in range(npts)]
    if control == "mixed":   # negative control: one series through n = 1, 2, 3, ... (both parities)
        odd_ns = list(range(1, npts + 1))
        even_ns = list(range(2, npts + 2))
    Z = {}
    for n in odd_ns + even_ns:
        Z[n] = chain_weights(n, ntrees, R.ORDER)
    print(f"QMAX = {QMAX}, trees: {ntrees}, odd n = {odd_ns}, even n = {even_ns}")
    all_ok = True
    for q in range(1, QMAX + 1):
        dodd, deven = q // 2, (q - 1) // 2
        if control == "lowdeg":   # negative control: degree bound one too small
            dodd, deven = max(dodd - 1, 0), max(deven - 1, 0)
        maxdeg_odd = maxdeg_even = 0
        ndiff = 0
        bad = 0
        for t in R.BY_ORDER[q]:
            g = Fraction(1, R.GAMMA[t])
            res = {}
            for label, ns, d in (("odd", odd_ns, dodd), ("even", even_ns, deven)):
                vals = [Fraction(Z[n][t], n ** q) - g for n in ns]
                c0, ok, coef = fit_check(ns, vals, d)
                if not ok or c0 != 0:
                    bad += 1
                    print(f"  FAIL q={q} tree {t} {label}: const={c0} match={ok}")
                deg = max([k for k, c in enumerate(coef) if c != 0], default=0)
                res[label] = coef
                if label == "odd":
                    maxdeg_odd = max(maxdeg_odd, deg)
                else:
                    maxdeg_even = max(maxdeg_even, deg)
            co, ce = res["odd"], res["even"]
            ce = ce + [Fraction(0)] * (len(co) - len(ce))
            if co != ce:
                ndiff += 1
        all_ok &= bad == 0
        print(f"q={q:2d} trees={len(R.BY_ORDER[q]):6d} bound odd/even = {dodd}/{deven} "
              f"max degree reached odd/even = {maxdeg_odd}/{maxdeg_even} "
              f"trees with odd poly != even poly: {ndiff}  failures: {bad}")
    print("ALL HOLD" if all_ok else "SOME FAIL")


if __name__ == "__main__":
    main(int(sys.argv[1]), sys.argv[2] if len(sys.argv) > 2 else None)
