"""Refine a middle-system point (v6, v8, a, v10, d) to high precision by Newton's method (mpmath, numerical
Jacobian), starting from the nodes of a stored method.  python3 hp_middle.py METHOD_FILE DIGITS OUT"""
import sys, subprocess, os
import mpmath as mp
from fractions import Fraction as Fr
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
import exact_halves as H
from point1 import middle_residuals
D = int(sys.argv[2]); mp.mp.dps = D+40
H.set_field(lambda x: mp.mpf(x.numerator)/x.denominator if isinstance(x, Fr) else mp.mpf(x))
A = [[Fr(0)]*19 for _ in range(19)]
for l in open(sys.argv[1]):
    w = l.split()
    if w and w[0] == 'a': A[int(w[1])-1][int(w[2])-1] = Fr(w[3])
c = [mp.mpf(sum(r).numerator)/sum(r).denominator for r in A]
a0 = c[4]; P = [c[5]/a0, c[7]/a0, a0, c[9]/a0, 1-c[14]]          # v6, v8, a, v10, d from the nodes
def Fm(x): r = middle_residuals(*x); return [r[1], r[2], r[3], r[4], r[5]]
prec = 30
while True:
    f0 = Fm(P); Jm = mp.matrix(5, 5); h = mp.mpf(10)**(-mp.mp.dps//2)
    for j in range(5):
        Y = list(P); Y[j] += h; fj = Fm(Y)
        for i in range(5): Jm[i, j] = (fj[i]-f0[i])/h
    dx = mp.lu_solve(Jm, mp.matrix(f0)); P = [P[i]-dx[i] for i in range(5)]
    nd = max(abs(v) for v in dx)
    if nd < mp.mpf(10)**(-D-10): break
r = middle_residuals(*P)
print('max residual', mp.nstr(max(abs(v) for v in r), 3))
with open(sys.argv[3], 'w') as f:
    for nm, v in zip(('v6', 'v8', 'a', 'v10', 'd'), P): f.write('%s %s\n' % (nm, mp.nstr(v, D)))
