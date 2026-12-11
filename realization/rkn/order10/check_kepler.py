"""Global convergence test of a stored RKN method on the Kepler problem (eccentricity 0.5, one period 2 pi), in
mpmath (40 digits): y'' = -y/|y|^3, y(0) = (1-e, 0), y'(0) = (0, sqrt((1+e)/(1-e))); exact y(2 pi) = y(0).
Prints the error in (y, y') at t = 2 pi for N steps and the observed order log2(err(N)/err(2N)).
Usage: python3 check_kepler.py method.txt [N0=40] [levels=4]"""
import sys
import mpmath as mp
from check_local import read
mp.mp.dps = 40
A, c, d, b = read(sys.argv[1])
N0 = int(sys.argv[2]) if len(sys.argv) > 2 else 40
lev = int(sys.argv[3]) if len(sys.argv) > 3 else 4
e = mp.mpf(1) / 2


def f(y):
    r3 = (y[0] ** 2 + y[1] ** 2) ** mp.mpf(1.5)
    return [-y[0] / r3, -y[1] / r3]


def run(N):
    h = 2 * mp.pi / N
    y = [1 - e, mp.mpf(0)]; v = [mp.mpf(0), mp.sqrt((1 + e) / (1 - e))]
    s = len(c)
    for n in range(N):
        F = []
        for i in range(s):
            Y = [y[k] + c[i] * h * v[k] + h * h * mp.fsum(A[i][j] * F[j][k] for j in range(i)) for k in range(2)]
            F.append(f(Y))
        y, v = ([y[k] + h * v[k] + h * h * mp.fsum(b[i] * F[i][k] for i in range(s)) for k in range(2)],
                [v[k] + h * mp.fsum(d[i] * F[i][k] for i in range(s)) for k in range(2)])
    return max(abs(y[0] - (1 - e)), abs(y[1]), abs(v[0]), abs(v[1] - mp.sqrt((1 + e) / (1 - e))))


errs = [run(N0 * 2 ** k) for k in range(lev)]
print(sys.argv[1])
print('  N:', ' '.join(str(N0 * 2 ** k) for k in range(lev)))
print('  errors:', ' '.join(mp.nstr(x, 3) for x in errs))
print('  observed order:', ' '.join(f'{float(mp.log(errs[k] / errs[k + 1], 2)):.2f}' for k in range(lev - 1)))
