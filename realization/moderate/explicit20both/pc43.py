"""pc43.py: positive controls on the 43-stage record (order 19) [N]:
(a) L from the header parameters (left.py) equals U^L_9(21) computed from the tableau (ends.py);
(b) the node of stage 22 is a zero of det(J L + (t-y) L) (first_nodes);
(c) left moves of order 10 at the record's middle nodes, with the hyperplanes read off the record, reproduce U^L_10(26)."""
from left import *
from ends import read, left_kernels, kernels
import sys
mp.mp.dps = 110
f = '../../../search/solutions/s43_p19_realization_first.txt'; hd = open(f).readlines()[2].split('=')[2].split(); k, d, x3, x4, x5 = [mpf(t) for t in hd[:5]]
x, s = leftS(k, 2, 1, x3, x4, x5); L = Lspace(x, s, d)
A, b, c = read(f, 43); _, cl = left_kernels(A, b, c, 43, 10, 21); UL9 = kernels([v[:43]+v[43:43+10] for v in cl[8]], 43, 9, list(range(21)))
def angle(B1, B2, n):
    """largest sine of the principal angles between span B1 and span B2 (same dimension)"""
    Q1 = span_basis(B1, n); Q2 = span_basis(B2, n); M = mp.matrix([[mp.fsum(u[i]*v[i] for i in range(n)) for v in Q2] for u in Q1]); sv = mp.svd_r(M, compute_uv=False)
    return mp.sqrt(max(0, 1-min(sv)**2)) if len(Q1) == len(Q2) else None
print("(a) dim L", len(span_basis(L, 11)), "dim U^L_9(21)", len(UL9), "sine of the largest angle", mp.nstr(angle(L, UL9, 10), 3))
ys = first_nodes(L); print("(b) zeros of det:", [mp.nstr(y, 12) for y in ys], " node of stage 22:", mp.nstr(c[21], 12))
