"""Numerical order test for one M=3 method (23 stages, linear order 7) with real coefficients.
Parameters are chosen by a random search in double precision for small max(|a_ij|,|b_i|), then the method is rebuilt
with 120 digits.  Linear problem: y' = M(t) y, M(t) = M0 + t M1 + t^2 M2 (3x3, noncommuting), one step from t0 = 3/10.
Nonlinear problem: autonomous x' = y w, y' = -x w + x^2, w' = x y / 2.  References: Taylor series with 90 terms."""
import random, sys
import mpmath as mp
from construct import build
mp.mp.dps = 120
M = int(sys.argv[1]); trials = int(sys.argv[2])
def params(seed, F):
    rg = random.Random(seed); n = M * (M + 1) * (4 * M - 1) // 6
    N = 4 * n; grid = rg.sample(range(1, N + 1), n); it = iter(grid); sc = rg.choice([.5, 1, 2])
    def nu(m, d): return F(rg.uniform(-1, 1) * sc)
    return nu, (lambda m, l, i: F(next(it)) / N)
res = []
for sd in range(trials):
    nu, nd = params(sd, float)
    try: s = build(M, float, nu, nd)
    except ArithmeticError: continue
    am = max(abs(x) for r in s.normalized() for x in r); k = M * (M + 1) // 2
    bm = max(abs(sum(s.B[d][i] / (d + 1) for d in range(k + 1)) * s.z[i]) for i in range(len(s.c)))
    res.append((max(am, bm), am, bm, sd))
res.sort(); med = lambda i: sorted(r[i] for r in res)[len(res) // 2]
print(f"{len(res)} random choices (double precision): median max|a| {med(1):.3g}, median max|b| {med(2):.3g}; smallest max|a| {min(r[1] for r in res):.3g}, smallest max|b| {min(r[2] for r in res):.3g}")
sd = res[0][3]; nu, nd = params(sd, mp.mpf)
s = build(M, mp.mpf, nu, nd); A = s.normalized(); n = len(A); c = [mp.fsum(r) for r in A]; k = M * (M + 1) // 2
b = [mp.fsum(s.B[d][i] / (d + 1) for d in range(k + 1)) * s.z[i] for i in range(n)]
res1 = 0; lev = [([mp.mpf(1)] * n, mp.mpf(1))]
for j in range(k + 1):
    res1 = max([res1] + [abs(mp.fdot(b, v) - q / (j + 1)) for v, q in lev])
    if j < k: lev = [t for v, q in lev for t in (([mp.fdot(r, v) for r in A], q / (j + 1)), ([x * y for x, y in zip(c, v)], q))]
amax = max(abs(x) for r in A for x in r); bmax = max(map(abs, b))
print(f"M={M} seed={sd}: n={n}, linear order {k+1}; max|a|={mp.nstr(amax,4)}, max|b|={mp.nstr(bmax,4)}, sum|b|={mp.nstr(mp.fsum(map(abs,b)),4)}, "
      f"c in [{mp.nstr(min(c),4)},{mp.nstr(max(c),4)}], largest residual of all {2**(k+1)-1} word conditions {mp.nstr(res1,3)}")
Ac = [mp.fdot(r, c) for r in A]; assert res1 < mp.mpf(10) ** (-60)
print("b.(Ac)^2 - 1/20 =", mp.nstr(mp.fdot(b, [x * x for x in Ac]) - mp.mpf(1) / 20, 5))
Ms = [mp.matrix([[0, 1, 2], [-1, 1, 0], [1, 0, -1]]), mp.matrix([[1, 0, -1], [2, 0, 1], [0, 1, 1]]), mp.matrix([[0, -1, 1], [1, 1, 0], [-2, 0, 1]])]
print("commutator [M0,M1] norm:", mp.nstr(mp.mnorm(Ms[0] * Ms[1] - Ms[1] * Ms[0], 1), 3))
t0 = mp.mpf(3) / 10; T = [Ms[0] + t0 * Ms[1] + t0 ** 2 * Ms[2], Ms[1] + 2 * t0 * Ms[2], Ms[2]]   # in powers of t - t0
def flin(t, y): return (T[0] + t * T[1] + t * t * T[2]) * y
def exact_lin(y0, h):
    Y = [y0]
    for m in range(90):
        v = mp.zeros(3, 1)
        for u in range(3):
            if m - u >= 0: v += T[u] * Y[m - u]
        Y.append(v / (m + 1))
    r = mp.zeros(3, 1)
    for m in range(90, -1, -1): r = r * h + Y[m]
    return r
def fnl(t, y): return mp.matrix([y[1] * y[2], -y[0] * y[2] + y[0] ** 2, y[0] * y[1] / 2])
def exact_nl(y0, h):
    Y = [[y0[i]] for i in range(3)]
    pr = lambda a, b_, m: mp.fsum(a[u] * b_[m - u] for u in range(m + 1))
    for m in range(90):
        x, y, w = Y
        n0, n1, n2 = pr(y, w, m), -pr(x, w, m) + pr(x, x, m), pr(x, y, m) / 2
        for i, v in enumerate((n0, n1, n2)): Y[i].append(v / (m + 1))
    return mp.matrix([mp.polyval(q[::-1], h) for q in Y])
def step(f, y0, h):
    K = []
    for i in range(n):
        Yi = y0.copy()
        for j in range(i):
            if A[i][j] != 0: Yi += h * A[i][j] * K[j]
        K.append(f(c[i] * h, Yi))
    r = y0.copy()
    for i in range(n): r += h * b[i] * K[i]
    return r
for name, f, ex in (("linear y'=M(t)y", flin, exact_lin), ("nonlinear", fnl, exact_nl)):
    y0 = mp.matrix([1, mp.mpf(1) / 2, -mp.mpf(1) / 3]); pe = None; print(name)
    for q in range(4, 15, 2):
        h = mp.mpf(2) ** -q; e = mp.norm(step(f, y0, h) - ex(y0, h)); rate = "" if pe is None else mp.nstr(mp.log(pe / e, 2) / 2, 7)
        print(f"  h=2^-{q:<3d} error {mp.nstr(e, 5):>14s}  exponent {rate}"); pe = e
