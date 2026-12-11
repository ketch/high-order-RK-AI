"""High-precision Gauss-Newton refinement of a small DIRK tableau with a_11 held fixed.

usage: python3 refine_dirk.py FILE ORDER A11 [DPS=80] [ITERS=40]
Unknowns: all a_ij (j <= i) except a_11, and b. Residuals: b Phi(t) - 1/gamma(t) for all trees of size <= ORDER.
Step: minimum-norm least-squares step from an SVD (singular values below 1e-40 * max dropped).
Prints the residual norm per iteration, the singular values of the final Jacobian, and the refined tableau.
"""
import sys
from fractions import Fraction
import mpmath as mp
from rkcore import read_tableau, trees

path, p, a11 = sys.argv[1], int(sys.argv[2]), Fraction(sys.argv[3])
mp.mp.dps = int(sys.argv[4]) if len(sys.argv) > 4 else 80
iters = int(sys.argv[5]) if len(sys.argv) > 5 else 40
s, A0, b0 = read_tableau(path)
T, by = trees(p)
import os
# optional extra entries held at zero: env FIXZERO="a4,4 b1" (1-based)
fixA, fixB = set(), set()
for tok in os.environ.get('FIXZERO', '').split():
    if tok[0] == 'a':
        i, j = tok[1:].split(',')
        fixA.add((int(i) - 1, int(j) - 1))
    elif tok[0] == 'b':
        fixB.add(int(tok[1:]) - 1)
idx = [(i, j) for i in range(s) for j in range(i + 1) if (i, j) != (0, 0) and (i, j) not in fixA]
bidx = [i for i in range(s) if i not in fixB]


def unpack(x):
    A = [[mp.mpf(0)] * s for _ in range(s)]
    A[0][0] = mp.mpf(a11.numerator) / a11.denominator
    for k, (i, j) in enumerate(idx):
        A[i][j] = x[k]
    b = [mp.mpf(0)] * s
    for k, i in enumerate(bidx):
        b[i] = x[len(idx) + k]
    return A, b


def resid(x):
    A, b = unpack(x)
    Phi, APhi, out = [], [], []
    for (ch, n, g) in T:
        if not ch:
            v = [mp.mpf(1)] * s
        else:
            v = APhi[ch[0]][:]
            for c in ch[1:]:
                v = [u * w for u, w in zip(v, APhi[c])]
        Phi.append(v)
        APhi.append([mp.fsum(A[i][j] * v[j] for j in range(i + 1)) for i in range(s)])
        out.append(mp.fsum(b[i] * v[i] for i in range(s)) - mp.mpf(1) / g)
    return out


x = [mp.mpf(A0[i][j].numerator) / A0[i][j].denominator for (i, j) in idx] + \
    [mp.mpf(b0[i].numerator) / b0[i].denominator for i in bidx]
x0 = x[:]
n = len(x)
h = mp.mpf(10) ** (-(mp.mp.dps // 3))
for it in range(iters):
    r = resid(x)
    nr = mp.sqrt(mp.fsum(v * v for v in r))
    print('iter %2d  |r| = %s' % (it, mp.nstr(nr, 5)))
    if nr < mp.mpf(10) ** (-(mp.mp.dps - 15)):
        break
    J = mp.matrix(len(r), n)
    for k in range(n):
        xp = x[:]; xm = x[:]
        xp[k] += h; xm[k] -= h
        rp, rm = resid(xp), resid(xm)
        for m in range(len(r)):
            J[m, k] = (rp[m] - rm[m]) / (2 * h)
    U, S, V = mp.svd_r(J)
    smax = max(S)
    step = [mp.mpf(0)] * n
    for k in range(len(S)):
        if S[k] > smax * mp.mpf(10) ** -40:
            coef = mp.fsum(U[m, k] * r[m] for m in range(len(r))) / S[k]
            for l in range(n):
                step[l] += coef * V[k, l]
    x = [x[l] - step[l] for l in range(n)]
print('singular values of J at the end:', [mp.nstr(v, 3) for v in S])
print('number of unknowns %d, equations %d' % (n, len(r)))
print('entries held at zero:', os.environ.get('FIXZERO', ''))
print('max change from stored values (free unknowns): %s' % mp.nstr(max(abs(x[l] - x0[l]) for l in range(n)), 3))
A, b = unpack(x)
c = [mp.fsum(row) for row in A]
print('c =', [mp.nstr(v, 12) for v in c])
print('b =', [mp.nstr(v, 12) for v in b])
print('diag =', [mp.nstr(A[i][i], 12) for i in range(s)])
for i in range(s):
    for j in range(i + 1):
        print('a %d %d %s' % (i + 1, j + 1, mp.nstr(A[i][j], 50)))
for i in range(s):
    print('b %d %s' % (i + 1, mp.nstr(b[i], 50)))
