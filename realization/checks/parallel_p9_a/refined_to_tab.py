# Checker A: refined c-free point from newton_a.py ("Re Im" per line: c, b, a_ij for level(j)<level(i)) ->
# full complex tableau "a i j Re Im" / "b i Re Im" with stage 1 added by (R1): a_i1 = c_i - sum_j a_ij,
# b_1 = 1 - sum b. Usage: python3 refined_to_tab.py widths infile outfile dps
import sys
import mpmath as mp
widths = [int(x) for x in sys.argv[1].split(',')]; mp.mp.dps = int(sys.argv[4]) + 10
lev = [L + 1 for L, w in enumerate(widths) for _ in range(w)]; s = len(lev)
apos = [(i, j) for i in range(s) for j in range(s) if lev[j] < lev[i]]
z = []
for line in open(sys.argv[2]):
    if line.startswith('#') or not line.strip():
        continue
    re, im = line.split(); z.append(mp.mpc(mp.mpf(re), mp.mpf(im)))
assert len(z) == 2 * s + len(apos)
c, b = z[:s], z[s:2 * s]
A = {(i + 2, j + 2): z[2 * s + k] for k, (i, j) in enumerate(apos)}
for i in range(s):
    A[(i + 2, 1)] = c[i] - mp.fsum(v for (ii, jj), v in A.items() if ii == i + 2)
nd = int(sys.argv[4])
with open(sys.argv[3], 'w') as f:
    f.write('# full tableau rebuilt by refined_to_tab.py from %s\n' % sys.argv[2])
    for (i, j) in sorted(A):
        f.write('a %d %d %s %s\n' % (i, j, mp.nstr(A[(i, j)].real, nd), mp.nstr(A[(i, j)].imag, nd)))
    for i, v in enumerate([1 - mp.fsum(b)] + b):
        f.write('b %d %s %s\n' % (i + 1, mp.nstr(v.real, nd), mp.nstr(v.imag, nd)))
