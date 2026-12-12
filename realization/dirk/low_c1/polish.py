"""High-precision Gauss-Newton polish of a DIRK tableau (all rooted trees through order p).

usage: python3 polish.py p s solfile lineno out.txt DPS fix1 fix2 ...
  solfile: a .sol file from search.py (lineno = index of the data line, 0-based, comment lines skipped)
           or a tableau file in the 'a i j value' / 'b i value' layout (lineno ignored, give -1)
  fix:     a<i>.<j>=<value> or b<i>=<value>  (value may be a fraction such as 1/4); 's' allowed for i, j
Steps: minimum-norm Gauss-Newton steps from the SVD of the Jacobian in the free variables (singular values below
1e-25 * max are dropped).  Prints the residual per step, the singular values at the end (rank deficiency = local
dimension of the solution set in the free variables, if the Jacobian has locally constant rank), and writes the
tableau with a header.
"""
import sys
from fractions import Fraction
import numpy as np
import mpmath as mpm
from mpmath import mp, mpf
from dirk_eval import tree_table

p, s, solf, lineno, outf, dps = (int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], int(sys.argv[4]),
                                 sys.argv[5], int(sys.argv[6]))
fixes = sys.argv[7:]
mp.dps = dps
order, gamma, left, right, kids = tree_table(p)
nt = len(order)
nA = s * (s + 1) // 2
nx = nA + s
aidx = lambda i, j: i * (i + 1) // 2 + j

# read start
if lineno >= 0:
    data = [l for l in open(solf) if l.strip() and not l.startswith('#')]
    x = [mpf(v) for v in data[lineno].split()]
else:
    x = [mpf(0)] * nx
    for l in open(solf):
        w = l.split()
        if not w or w[0].startswith('#'):
            continue
        if w[0] == 'a':
            x[aidx(int(w[1]) - 1, int(w[2]) - 1)] = mpf(w[3])
        elif w[0] == 'b':
            x[nA + int(w[1]) - 1] = mpf(w[2])
fixed = {}
for f in fixes:
    f = f.replace('s', str(s))
    key, val = f.split('=')
    v = mpf(Fraction(val).numerator) / Fraction(val).denominator
    if key[0] == 'a':
        i, j = [int(t) - 1 for t in key[1:].split('.')]
        fixed[aidx(i, j)] = v
    else:
        fixed[nA + int(key[1:]) - 1] = v
for k, v in fixed.items():
    x[k] = v
free = [m for m in range(nx) if m not in fixed]


def resjac(x):
    A = [[x[aidx(i, j)] if j <= i else mpf(0) for j in range(s)] for i in range(s)]
    b = x[nA:]
    P = [None] * nt
    dP = [None] * nt          # dP[k][i] = dict var -> derivative (A vars only)
    P[0] = [mpf(1)] * s
    dP[0] = [dict() for _ in range(s)]
    for k in range(1, nt):
        L, R = left[k], right[k]
        g = []; dg = []
        for i in range(s):
            acc = mpf(0); d = {}
            for j in range(i + 1):
                if A[i][j] != 0:
                    acc += A[i][j] * P[R][j]
                    for m, v in dP[R][j].items():
                        d[m] = d.get(m, 0) + A[i][j] * v
                d[aidx(i, j)] = d.get(aidx(i, j), 0) + P[R][j]
            g.append(acc); dg.append(d)
        P[k] = [P[L][i] * g[i] for i in range(s)]
        dk = []
        for i in range(s):
            d = {m: v * g[i] for m, v in dP[L][i].items()}
            for m, v in dg[i].items():
                d[m] = d.get(m, 0) + P[L][i] * v
            dk.append(d)
        dP[k] = dk
    r = []; J = []
    for k in range(nt):
        w = int(gamma[k])
        r.append(w * sum(b[i] * P[k][i] for i in range(s)) - 1)
        row = [mpf(0)] * nx
        for i in range(s):
            for m, v in dP[k][i].items():
                row[m] += w * b[i] * v
            row[nA + i] = w * P[k][i]
        J.append(row)
    return r, J


def norm(v):
    return mpm.sqrt(sum(t * t for t in v))


for it in range(60):
    r, J = resjac(x)
    nr = norm(r)
    print('step %d residual %s' % (it, mpm.nstr(nr, 5)), flush=True)
    if nr < mpf(10) ** (-(dps - 12)):
        break
    Jf = mpm.matrix([[J[k][m] for m in free] for k in range(nt)])
    U, S, V = mpm.svd_r(Jf)
    smax = max(S)
    dz = [mpf(0)] * len(free)
    rv = mpm.matrix(r)
    for q in range(len(S)):
        if S[q] > smax * mpf(10) ** -25:
            coef = sum(U[k, q] * rv[k] for k in range(nt)) / S[q]
            for m in range(len(free)):
                dz[m] -= coef * V[q, m]
    for t, m in enumerate(free):
        x[m] += dz[t]
r, J = resjac(x)
Jf = mpm.matrix([[J[k][m] for m in free] for k in range(nt)])
S = sorted(mpm.svd_r(Jf, compute_uv=False), reverse=True)
small = [v for v in S if v < max(S) * mpf(10) ** -20]
print('final residual', mpm.nstr(norm(r), 5), '; free variables', len(free), '; singular values: largest',
      mpm.nstr(S[0], 4), 'smallest above 1e-20*max', mpm.nstr(min(v for v in S if v not in small), 4),
      '; number below 1e-20*max', len(small))
A = [[x[aidx(i, j)] for j in range(i + 1)] for i in range(s)]
c = [sum(row) for row in A]
print('c =', [mpm.nstr(v, 8) for v in c])
print('diag =', [mpm.nstr(A[i][i], 8) for i in range(s)])
print('b =', [mpm.nstr(v, 8) for v in x[nA:]])
with open(outf, 'w') as f:
    f.write('# DIRK, %d stages, order %d. Gauss-Newton polish at %d digits (polish.py) of %s line %d; fixed: %s.\n'
            % (s, p, dps, solf.split('/')[-1], lineno, ' '.join(fixes) or 'none'))
    f.write('# residual 2-norm over all %d rooted trees through order %d (gamma*b.Phi-1): %s; Jacobian in the %d free '
            'variables has %d singular values below 1e-20*max.\n' % (nt, p, mpm.nstr(norm(r), 3), len(free), len(small)))
    f.write('# layout: a i j value (lower triangle incl. diagonal), b i value; c = A 1.\n')
    nd = dps - 10
    for i in range(s):
        for j in range(i + 1):
            f.write('a %d %d %s\n' % (i + 1, j + 1, mpm.nstr(A[i][j], nd, min_fixed=-1, max_fixed=2) if A[i][j] != 0 else '0'))
    for i in range(s):
        f.write('b %d %s\n' % (i + 1, mpm.nstr(x[nA + i], nd, min_fixed=-1, max_fixed=2) if x[nA + i] != 0 else '0'))
