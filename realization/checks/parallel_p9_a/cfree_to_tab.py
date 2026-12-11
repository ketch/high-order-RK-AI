# Checker A: c-free point (one real number per line: c (s), b (s), a_ij for level(j)<level(i), row-major;
# stages 2..s+1 on levels given by widths) -> tableau file "a i j value" / "b i value" with stage 1 added
# (a_i1 = c_i - sum_j a_ij, b_1 = 1 - sum b). Usage: python3 cfree_to_tab.py widths infile outfile
import sys
from fractions import Fraction
widths = [int(x) for x in sys.argv[1].split(',')]
lev = [L + 1 for L, w in enumerate(widths) for _ in range(w)]; s = len(lev)
apos = [(i, j) for i in range(s) for j in range(s) if lev[j] < lev[i]]
z = [Fraction(x.strip()) for x in open(sys.argv[2]) if x.strip()]
assert len(z) == 2 * s + len(apos), len(z)
c, b = z[:s], z[s:2 * s]
A = {(i + 2, j + 2): z[2 * s + k] for k, (i, j) in enumerate(apos)}
for i in range(s):
    A[(i + 2, 1)] = c[i] - sum(v for (ii, jj), v in A.items() if ii == i + 2)
with open(sys.argv[3], 'w') as f:
    f.write('# converted by cfree_to_tab.py from %s (exact rational arithmetic on the float64 decimals)\n' % sys.argv[2])
    for (i, j) in sorted(A):
        if A[(i, j)] != 0:
            f.write('a %d %d %.17e\n' % (i, j, float(A[(i, j)])))
    for i, v in enumerate([1 - sum(b)] + b):
        f.write('b %d %s\n' % (i + 1, '%.17e' % float(v)))
