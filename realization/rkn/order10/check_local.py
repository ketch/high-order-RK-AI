"""Independent order check of stored RKN methods by local errors on random polynomial problems.
No tree theory is used.  For each of NPROB problems y'' = f(t, y), y in R^3, with
    f_i(t, y) = a_i + sum_j B_ij y_j + t sum_j C_ij y_j + sum_{j<=k} D_ijk y_j y_k + E_i t^2 + F_i y_1 y_2 y_3
(random coefficients in [-1, 1], seeded), one step of the method from t = 0 is compared with mpmath.odefun (Taylor
series) for h = 0.2, 0.1, 0.05, 0.025; the error is the max over the components of y and y'.  The observed order is
log2(err(h)/err(h/2)) - 1; order p shows as values near p for all problems.
Usage: python3 check_local.py [--dps 60] [--nprob 3] method1.txt [method2.txt ...]
"""
import sys
import random
import mpmath as mp

args = sys.argv[1:]
dps, nprob = 60, 3
while args and args[0].startswith('--'):
    if args[0] == '--dps':
        dps = int(args[1])
    elif args[0] == '--nprob':
        nprob = int(args[1])
    args = args[2:]
mp.mp.dps = dps


def read(fn):
    A, c, d, b = {}, {}, {}, {}
    for line in open(fn):
        if line.startswith('#') or not line.strip():
            continue
        f = line.split()
        v = f[-1]
        val = mp.mpf(int(v.split('/')[0])) / int(v.split('/')[1]) if '/' in v else mp.mpf(v)
        if f[0] == 'a':
            A[(int(f[1]) - 1, int(f[2]) - 1)] = val
        else:
            {'c': c, 'd': d, 'b': b}[f[0]][int(f[1]) - 1] = val
    s = len(c)
    return [[A.get((i, j), mp.mpf(0)) for j in range(s)] for i in range(s)], [c[i] for i in range(s)], \
        [d[i] for i in range(s)], [b[i] for i in range(s)]


def problem(seed):
    rnd = random.Random(seed)
    r = lambda: mp.mpf(rnd.randint(-1000, 1000)) / 1000
    n = 3
    a = [r() for _ in range(n)]
    B = [[r() for _ in range(n)] for _ in range(n)]
    C = [[r() for _ in range(n)] for _ in range(n)]
    D = [{(j, k): r() for j in range(n) for k in range(j, n)} for _ in range(n)]
    E = [r() for _ in range(n)]
    F = [r() for _ in range(n)]
    y0 = [r() for _ in range(n)]
    v0 = [r() for _ in range(n)]

    def f(t, y):
        return [a[i] + mp.fsum(B[i][j] * y[j] for j in range(n)) + t * mp.fsum(C[i][j] * y[j] for j in range(n))
                + mp.fsum(D[i][jk] * y[jk[0]] * y[jk[1]] for jk in D[i]) + E[i] * t * t + F[i] * y[0] * y[1] * y[2]
                for i in range(n)]
    return f, y0, v0


def step(A, c, d, b, f, y0, v0, h):
    s, n = len(c), len(y0)
    F = []
    for i in range(s):
        Y = [y0[k] + c[i] * h * v0[k] + h * h * mp.fsum(A[i][j] * F[j][k] for j in range(i)) for k in range(n)]
        F.append(f(c[i] * h, Y))
    y1 = [y0[k] + h * v0[k] + h * h * mp.fsum(b[i] * F[i][k] for i in range(s)) for k in range(n)]
    v1 = [v0[k] + h * mp.fsum(d[i] * F[i][k] for i in range(s)) for k in range(n)]
    return y1, v1


if __name__ == '__main__':
    hs = [mp.mpf(1) / 5 / 2 ** k for k in range(4)]
    for fn in args:
        A, c, d, b = read(fn)
        print(fn)
        for seed in range(1, nprob + 1):
            f, y0, v0 = problem(seed)
            n = len(y0)
            sol = mp.odefun(lambda t, z: z[n:] + f(t, z[:n]), 0, y0 + v0)
            errs = []
            for h in hs:
                y1, v1 = step(A, c, d, b, f, y0, v0, h)
                z = sol(h)
                errs.append(max(abs(y1[k] - z[k]) for k in range(n)) if True else 0)
                errs[-1] = max(errs[-1], max(abs(v1[k] - z[n + k]) for k in range(n)))
            rates = [float(mp.log(errs[i] / errs[i + 1], 2)) - 1 for i in range(len(hs) - 1)]
            print(f'  problem {seed}: errors ' + ' '.join(mp.nstr(e, 3) for e in errs) + '  observed order ' + ' '.join(f'{x:.2f}' for x in rates))
