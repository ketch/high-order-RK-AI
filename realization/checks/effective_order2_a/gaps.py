"""Checker A: node gaps, coefficient size and smallest |b_i| of method files (own parser, indep.read), 40 digits.
For pairs of equal nodes (gap < 1e-30) also the max difference of the two rows of A (stage-wise, padded)."""
import sys, os
import mpmath as mp
sys.path.insert(0, os.path.expanduser('~/rk_chk_eff_a'))
import indep
mp.mp.dps = 40
small = 0
for path in sys.argv[1:]:
    A, b, _ = indep.read(path)
    s = len(b)
    c = [mp.fsum(r) for r in A]
    gaps = sorted((abs(c[i] - c[j]), i + 1, j + 1) for i in range(s) for j in range(i + 1, s))
    g, i, j = gaps[0]
    extra = ""
    if g < mp.mpf(10) ** -30:
        rowdiff = max(abs(A[i - 1][k] - A[j - 1][k]) for k in range(s))
        extra = " EQUAL NODES: max |row %d - row %d| = %s, b_%d = %s, b_%d = %s" % (i, j, mp.nstr(rowdiff, 5), i, mp.nstr(b[i - 1], 5), j, mp.nstr(b[j - 1], 5))
    if mp.mpf(10) ** -30 <= g < mp.mpf(10) ** -3:
        small += 1
    mc = max([abs(x) for r in A for x in r] + [abs(x) for x in b])
    print("%-40s min gap %-9s (stages %d,%d) max coef %-8s min|b| %-9s c_s-1 %s%s" % (os.path.basename(path), mp.nstr(g, 3), i, j, mp.nstr(mc, 4), mp.nstr(min(abs(x) for x in b), 3), mp.nstr(c[-1] - 1, 3), extra))
print("methods with 0 < min gap < 1e-3:", small)
