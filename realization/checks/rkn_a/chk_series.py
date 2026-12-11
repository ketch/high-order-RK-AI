"""Checker A: order of RKN methods from exact power series in h (no trees).

Test problem (polynomial, non-autonomous, coupled, nonlinear; rational data):
   y1'' = y2^2 + t*y1 + 1,   y2'' = y1*y2 - t^2 + y1^2 + 3*t*y2,   y(0) = (1/3, -1/2), y'(0) = (2/5, 1/7).
Exact solution: Taylor series by Picard iteration y = y0 + t y0' + J^2 f(t, y), exact Fractions.
Method: Y_i(h) = y0 + c_i h y0' + h^2 sum_j abar_ij f(c_j h, Y_j(h)) as truncated series in h; then y1, y1'.
Observed order = largest q with all coefficients of h^0..h^q of y1 - y(h) and y1' - y'(h) zero.
(Agreement for one problem shows order >= q for that problem; for a check of the tree-based order this is used
in the direction 'tree order p => series order >= p', and 'series order = p' exhibits a failing condition at p+1.)
Usage: python3 chk_series.py method_file [...]   (files in the layout of realization/rkn/methods/)
"""
import sys
from fractions import Fraction as Fr

N = 12   # truncation degree in h


def smul(a, b):
    r = [Fr(0)] * (N + 1)
    for i, x in enumerate(a):
        if x:
            for j in range(N + 1 - i):
                if b[j]:
                    r[i + j] += x * b[j]
    return r


def sadd(*xs):
    r = [Fr(0)] * (N + 1)
    for x in xs:
        for i in range(N + 1):
            r[i] += x[i]
    return r


def sscale(a, k):
    return [k * x for x in a]


def const(v):
    r = [Fr(0)] * (N + 1)
    r[0] = Fr(v)
    return r


def f(t, y):
    y1, y2 = y
    f1 = sadd(smul(y2, y2), smul(t, y1), const(1))
    f2 = sadd(smul(y1, y2), sscale(smul(t, t), -1), smul(y1, y1), sscale(smul(t, y2), 3))
    return [f1, f2]


Y0 = [Fr(1, 3), Fr(-1, 2)]
V0 = [Fr(2, 5), Fr(1, 7)]


def exact():
    t = [Fr(0), Fr(1)] + [Fr(0)] * (N - 1)
    y = [const(Y0[k]) for k in range(2)]
    for it in range(N + 2):
        F = f(t, y)
        new = []
        for k in range(2):
            s = [Fr(0)] * (N + 1)
            s[0] = Y0[k]; s[1] = V0[k]
            for n in range(N - 1):
                s[n + 2] += F[k][n] / ((n + 1) * (n + 2))
            new.append(s)
        y = new
    F = f(t, y)
    v = []
    for k in range(2):
        s = [Fr(0)] * (N + 1); s[0] = V0[k]
        for n in range(N):
            s[n + 1] += F[k][n] / (n + 1)
        v.append(s)
    return y, v      # y(h), y'(h) as series in h (t = h)


def shift2(a):       # multiply by h^2
    return [Fr(0), Fr(0)] + a[:N - 1]


def shift1(a):
    return [Fr(0)] + a[:N]


def method(A, c, d, b):
    s = len(c)
    Fs = []
    for i in range(s):
        ti = [Fr(0), c[i]] + [Fr(0)] * (N - 1)
        Y = []
        for k in range(2):
            acc = [Fr(0)] * (N + 1); acc[0] = Y0[k]; acc[1] = c[i] * V0[k]
            inner = [Fr(0)] * (N + 1)
            for j in range(i):
                if A[i][j]:
                    inner = sadd(inner, sscale(Fs[j][k], A[i][j]))
            Y.append(sadd(acc, shift2(inner)))
        Fs.append(f(ti, Y))
    y1, v1 = [], []
    for k in range(2):
        acc = [Fr(0)] * (N + 1); acc[0] = Y0[k]; acc[1] = V0[k]
        sb = [Fr(0)] * (N + 1); sd = [Fr(0)] * (N + 1)
        for i in range(s):
            sb = sadd(sb, sscale(Fs[i][k], b[i]))
            sd = sadd(sd, sscale(Fs[i][k], d[i]))
        y1.append(sadd(acc, shift2(sb)))
        acc2 = [Fr(0)] * (N + 1); acc2[0] = V0[k]
        v1.append(sadd(acc2, shift1(sd)))
    return y1, v1


def read(fn):
    A, c, d, b = {}, {}, {}, {}
    for line in open(fn):
        if line.startswith('#') or not line.strip():
            continue
        x = line.split()
        if x[0] == 'a':
            A[(int(x[1]) - 1, int(x[2]) - 1)] = Fr(x[3])
        else:
            {'c': c, 'd': d, 'b': b}[x[0]][int(x[1]) - 1] = Fr(x[2])
    s = len(c)
    return ([[A.get((i, j), Fr(0)) for j in range(s)] for i in range(s)], [c[i] for i in range(s)],
            [d[i] for i in range(s)], [b[i] for i in range(s)])


def series_order(A, c, d, b, ye, ve):
    y1, v1 = method(A, c, d, b)
    q = -1
    for n in range(N + 1):
        if all(y1[k][n] == ye[k][n] and v1[k][n] == ve[k][n] for k in range(2)):
            q = n
        else:
            break
    return q


if __name__ == '__main__':
    ye, ve = exact()
    for fn in sys.argv[1:]:
        A, c, d, b = read(fn)
        print(fn, ' series order on the test problem:', series_order(A, c, d, b, ye, ve))
