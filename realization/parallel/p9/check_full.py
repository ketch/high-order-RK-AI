"""Independent check of a c-free point (cfree.jl layout, real or complex) as a full explicit tableau.

Rebuilds the method with stage 1 (level 0): a_i1 = c_i - sum_j a_ij, b_1 = 1 - sum b_i, and evaluates ALL caterpillar
conditions of order p in the original form b w 1 = int_0^1 Q_w for words w in A, C with |w| <= p-1 (exact targets as
fractions), with mpmath complex arithmetic. Also recomputes the levels (longest dependency chains, threshold 1e-30)
and checks A 1 = c.
Usage: python3 check_full.py p widths file [complex] [dps]
"""
import sys
from fractions import Fraction
import mpmath as mp

p = int(sys.argv[1]); widths = [int(x) for x in sys.argv[2].split(',')]; fn = sys.argv[3]
cx = len(sys.argv) > 4 and sys.argv[4] == 'complex'; mp.mp.dps = int(sys.argv[5]) if len(sys.argv) > 5 else 50
lev = [L + 1 for L, n in enumerate(widths) for _ in range(n)]; s = len(lev)
apos = [(i, j) for i in range(s) for j in range(s) if lev[j] < lev[i]]
nz = 2 * s + len(apos)
vals = [mp.mpf(x.strip()) for x in open(fn) if x.strip()]
assert len(vals) == (2 if cx else 1) * nz, len(vals)
z = [vals[k] + (1j * vals[nz + k] if cx else 0) for k in range(nz)]
c = z[:s]; b = z[s:2 * s]
S = s + 1  # full method: stage 0 = old stage 1
A = [[mp.mpc(0)] * S for _ in range(S)]
for q, (i, j) in enumerate(apos):
    A[i + 1][j + 1] = z[2 * s + q]
for i in range(s):
    A[i + 1][0] = c[i] - sum(A[i + 1][j] for j in range(1, S))
B = [1 - sum(b)] + list(b)
C = [mp.mpc(0)] + list(c)
# levels from the nonzero pattern
L = [0] * S
for i in range(S):
    for j in range(i):
        if abs(A[i][j]) > mp.mpf('1e-30'):
            L[i] = max(L[i], L[j] + 1)
rowsum = max(abs(sum(A[i]) - C[i]) for i in range(S))
# words w (|w| <= p-1) applied to the vector 1, with exact polynomials Q_w (Q_empty = 1)
worst = 0; n = 0
front = [([mp.mpc(1)] * S, [Fraction(1)])]
allw = list(front)
for l in range(1, p):
    new = []
    for col, q in front:
        new.append(([C[i] * col[i] for i in range(S)], [Fraction(0)] + q))
        new.append(([sum(A[i][j] * col[j] for j in range(i)) for i in range(S)],
                    [Fraction(0)] + [q[k] / (k + 1) for k in range(len(q))]))
    allw += new; front = new
for col, q in allw:
    tau = sum(q[k] / (k + 1) for k in range(len(q)))
    val = sum(B[i] * col[i] for i in range(S))
    worst = max(worst, abs(val / mp.mpf(tau.numerator) * tau.denominator - 1)); n += 1
print(f'{fn}: {n} word conditions (with repeats), max relative defect {mp.nstr(worst, 5)}; max |A1 - c| {mp.nstr(rowsum, 3)}')
print(f'levels {L}; depth {max(L) + 1}; max stages per level {max(L.count(k) for k in set(L))}')
print('max |imag part| of the tableau:', mp.nstr(max(max(abs(mp.im(x)) for x in row) for row in A), 5))
