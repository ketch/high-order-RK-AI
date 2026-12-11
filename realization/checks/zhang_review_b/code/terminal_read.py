"""Terminal reads: max |u_s| over orthonormal bases of F_5 and F_6 (Zhang: F_5 vanishes at the last unit stage;
b_s != 1/42 forces a vector of F_6 with nonzero last entry). usage: python3 terminal_read.py FILE"""
import sys
from rkcore import read_tableau, trees, FixedPoint, phi_all, Span
s, A, b = read_tableau(sys.argv[1]); fp = FixedPoint(130); S = fp.S
T, by = trees(7); Phi, _, _ = phi_all(fp, A, T, 7)
cf = [fp.fx(sum(r)) for r in A]
F = Span(fp); out = {}
for g in range(1, 7):
    for k in by[g + 1]:
        ch, sz, gam = T[k]
        cpow = [S] * s
        for _ in range(g):
            cpow = [fp.mul(x, y) for x, y in zip(cpow, cf)]
        F.add([Phi[k][i] - cpow[i] * sz // gam for i in range(s)])
    out[g] = max(abs(q[s - 1]) for q in F.Q) if F.Q else 0
print(sys.argv[1].split('/')[-1], 'max |last entry| over orthonormal basis of F_g, g=1..6:', [fp.tostr(out[g]) for g in range(1, 7)])
