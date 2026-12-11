"""Order check for all rooted trees through a given size, fixed-point arithmetic.

usage: python3 ordercheck.py FILE NMAX [DIGITS] [--perturb i j delta]
Prints max |b Phi(t) - 1/gamma(t)| for each tree size n = 1..NMAX.
"""
import sys, time
from fractions import Fraction
from rkcore import read_tableau, trees, FixedPoint, phi_all, order_defects

args = sys.argv[1:]
pert = None
if '--perturb' in args:
    k = args.index('--perturb')
    pert = (int(args[k + 1]), int(args[k + 2]), Fraction(args[k + 3]))
    args = args[:k] + args[k + 4:]
path, nmax = args[0], int(args[1])
D = int(args[2]) if len(args) > 2 else 130
t0 = time.time()
s, A, b = read_tableau(path)
if pert:
    i, j, d = pert
    A[i - 1][j - 1] += d
    print('perturbed a_%d,%d by %s' % (i, j, d))
fp = FixedPoint(D)
T, by = trees(nmax)
Phi, APhi, _ = phi_all(fp, A, T, nmax)
w = order_defects(fp, b, Phi, T, nmax)
print('file', path, 'stages', s, 'digits', D)
for n in sorted(w):
    print('size %2d  trees %6d  max defect %s' % (n, len(by[n]), fp.tostr(w[n])))
print('time %.1f s' % (time.time() - t0))
