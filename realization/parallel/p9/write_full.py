"""Write a c-free point (cfree.jl layout, real or complex) as a full explicit tableau file.

Stage 1 is added on level 0 with a_i1 = c_i - sum_j a_ij and b_1 = 1 - sum b_i (reduction R1 of NOTES.md).
Layout: lines "a i j re im" and "b i re im" (complex) or "a i j value" / "b i value" (real), nonzero entries only,
with a '#' header. Usage: python3 write_full.py p widths infile outfile [complex] [dps] [header text]
"""
import sys
import mpmath as mp

p = int(sys.argv[1]); widths = [int(x) for x in sys.argv[2].split(',')]; fin, fout = sys.argv[3], sys.argv[4]
cx = len(sys.argv) > 5 and sys.argv[5] == 'complex'; mp.mp.dps = int(sys.argv[6]) if len(sys.argv) > 6 else 80
header = sys.argv[7] if len(sys.argv) > 7 else ''
lev = [L + 1 for L, n in enumerate(widths) for _ in range(n)]; s = len(lev)
apos = [(i, j) for i in range(s) for j in range(s) if lev[j] < lev[i]]
nz = 2 * s + len(apos)
vals = [mp.mpf(x.strip()) for x in open(fin) if x.strip()]
assert len(vals) == (2 if cx else 1) * nz
z = [vals[k] + (1j * vals[nz + k] if cx else 0) for k in range(nz)]
c, b = z[:s], z[s:2 * s]
S = s + 1
A = {}
for q, (i, j) in enumerate(apos):
    A[(i + 2, j + 2)] = z[2 * s + q]
for i in range(s):
    A[(i + 2, 1)] = c[i] - sum(v for (ii, jj), v in A.items() if ii == i + 2)
B = [1 - sum(b)] + list(b)
nd = mp.mp.dps - 5


def fmt(v):
    v = mp.mpc(v)
    return f'{mp.nstr(v.real, nd)} {mp.nstr(v.imag, nd)}' if cx else mp.nstr(v.real, nd)


with open(fout, 'w') as fh:
    for ln in header.split('\\n'):
        fh.write('# ' + ln + '\n')
    for (i, j) in sorted(A):
        if A[(i, j)] != 0:
            fh.write(f'a {i} {j} {fmt(A[(i, j)])}\n')
    for i, v in enumerate(B):
        fh.write(f'b {i + 1} {fmt(v)}\n')
print('wrote', fout)
