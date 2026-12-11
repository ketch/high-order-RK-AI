"""Rank sequence e_j = dim span{Phi(t): grade(t) <= j} (grade = size - 1) and terminal/C(2) data of a DIRK tableau.

usage: python3 dirk_invariants.py FILE [JMAX=11] [DIGITS=120]
"""
import sys, time
from fractions import Fraction
from rkcore import read_tableau, trees, FixedPoint, phi_all, Span, check_gap

path = sys.argv[1]
jmax = int(sys.argv[2]) if len(sys.argv) > 2 else 11
D = int(sys.argv[3]) if len(sys.argv) > 3 else 120
t0 = time.time()
s, A, b = read_tableau(path)
fp = FixedPoint(D)
T, by = trees(jmax + 1)
Phi, APhi, Af = phi_all(fp, A, T, jmax + 1)
c = [sum(r) for r in A]
print('file', path, 'stages', s)
E = Span(fp)
e = []
snap = {}
for j in range(jmax + 1):
    for k in by[j + 1]:
        if E.dim() < s:
            E.add(Phi[k])
    e.append(E.dim())
    snap[j] = [q[:] for q in E.Q]
check_gap(E, 'E')
print('e_j, j=0..%d:' % jmax, e, ' gap (min accepted, max rejected):', E.gap())
g = [sum(A[i][j] * c[j] for j in range(s)) - c[i] ** 2 / 2 for i in range(s)]
print('C(2): max |Ac - c^2/2| = %.3e' % float(max(abs(x) for x in g)))
print('a_11 = %.3e, c_1 = %.3e, max |first row| = %.3e' % (float(A[0][0]), float(c[0]), float(max(abs(x) for x in A[0]))))
print('c_%d = %.15g, |c_%d - 1| = %.3e, a_%d,%d = %.3e, b_%d = %.10g' % (
    s, float(c[-1]), s, float(abs(c[-1] - 1)), s, s, float(A[s - 1][s - 1]), s, float(b[-1])))
D1 = [sum(A[i][j] * b[i] for i in range(s)) - (1 - c[j]) * b[j] for j in range(s)]
w = [(1 - c[i]) * b[i] for i in range(s)]
D2 = [sum(A[i][j] * w[i] for i in range(s)) - (1 - c[j]) ** 2 * b[j] / 2 for j in range(s)]
print('max |D_1| = %.3e, max |D_2| = %.3e' % (float(max(abs(x) for x in D1)), float(max(abs(x) for x in D2))))
es = [0] * s
es[-1] = fp.S
E7 = Span(fp)
E7.Q = snap[7]
print('relative residual of e_%d against E_7: %s, against E_6: %s' % (
    s, fp.tostr(E7.residual(es)[0]), fp.tostr((lambda S6: (setattr(S6, 'Q', snap[6]), S6.residual(es)[0])[1])(Span(fp)))))
print('zero weights (|b_i| < 1e-50):', [i + 1 for i in range(s) if abs(b[i]) < Fraction(1, 10 ** 50)])
print('support of Ac - c^2/2 ... (C(2) holds if empty):', [i + 1 for i in range(s) if abs(g[i]) > Fraction(1, 10 ** 50)])
print('time %.1f s' % (time.time() - t0))
