"""Positive control for the mpmath truncation test of check_conj.py: the same least-squares code on the
exact GBS(2,4,6,8,10) tableau, levels <= 8, linear order 9 (exactly solvable by trunc_gbs.py)."""
import sys, mpmath
from fractions import Fraction
from check_conj import read_tableau, to_frac, trees_up_to, gamma, is_caterpillar, Weights, levels
mpmath.mp.dps = 150
s, Araw, braw, _ = read_tableau(sys.argv[1])
A = {k: to_frac(v) for k, v in Araw.items()}; b = {k: to_frac(v) for k, v in braw.items()}
lev = levels(s, A)
cv = lambda v: mpmath.mpf(v.numerator) / v.denominator
Wm = Weights(s, {k: cv(v) for k, v in A.items()}, {k: cv(v) for k, v in b.items()}, mpmath.mpf(0), mpmath.mpf(1))
trees = trees_up_to(9)
for maxlev, p_t in [(8, 9), (7, 8)]:
    idx = [i + 1 for i in range(s) if lev[i] <= maxlev]
    rows, rhs = [], []
    for n in range(1, p_t + 1):
        for t in trees[n]:
            if is_caterpillar(t):
                ph = Wm.Phi(t); g = gamma(t)
                rows.append([g * ph[i - 1] for i in idx]); rhs.append(mpmath.mpf(1))
    U, S, V = mpmath.svd_r(mpmath.matrix(rows))
    Sl = [S[i] for i in range(len(S))]
    k = sum(1 for x in Sl if x > Sl[0] * mpmath.mpf(10) ** -40)
    y = U.T * mpmath.matrix(rhs)
    rr = mpmath.sqrt(len(rhs) - sum(y[i] ** 2 for i in range(k)))
    print(f'control GBS: linear order {p_t}, levels <= {maxlev} ({len(idx)} stages, {len(rows)} rows): rank {k}, residual {mpmath.nstr(rr, 3)}')
