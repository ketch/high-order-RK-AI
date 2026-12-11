"""Series test of an explicit RK tableau (checker B of realization/certify29, 2026-12-11). Own program, mpmath only. [N]

For random autonomous systems y' = f(y) in dimension m with
    f_i(y) = c_i + sum_j B_ij y_j + sum_{j<=k} Q_ijk y_j y_k + D_i exp(sum_j L_ij y_j)
(random rationals from a seeded generator; the exponential makes every derivative of f nonzero, so every elementary differential
occurs), the one-step map of the method and the exact flow are expanded as power series in h, truncated after h^N, with y(0) = y0.
Exact flow: N Picard iterations Y <- y0 + int_0^h f(Y). Method: Y_i = y0 + sum_j a_ij h f(Y_j), y1 = y0 + sum_j b_j h f(Y_j).
Printed: for q = 1..N the relative defect max_i |y1_q,i - y_q,i| / max_i |y_q,i| of the coefficient of h^q. Order p means the
coefficients of h^1..h^p agree for every f; a random f detects a failing order with probability 1 (it would need an exact cancellation).
Also printed: (j+1) b c^j - 1 for j = 0..N-1 (c = row sums of A).

usage: python3 -B own_series29.py TABLEAU.txt DIGITS N SEED:M[,SEED:M...] [perturb=a:i:j:eps|b:i:eps]
"""
import sys, random, time
import mpmath
from mpmath import mpf
T0 = time.time()
fn, dps, N, systems = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
pert = sys.argv[5][8:] if len(sys.argv) > 5 else ''
mpmath.mp.dps = dps
A = {}; b = {}
for line in open(fn):
    if line.startswith('#') or not line.strip(): continue
    t = line.split()
    if t[0] == 'a': A[(int(t[1]), int(t[2]))] = mpf(t[3])
    elif t[0] == 'b': b[int(t[1])] = mpf(t[2])
s = max(b); Am = [[A.get((i+1, j+1), mpf(0)) for j in range(s)] for i in range(s)]; bv = [b.get(i+1, mpf(0)) for i in range(s)]
assert all(Am[i][j] == 0 for i in range(s) for j in range(i, s)), 'not explicit'
if pert:
    p = pert.split(':')
    if p[0] == 'a': Am[int(p[1])-1][int(p[2])-1] += mpf(p[3])
    else: bv[int(p[1])-1] += mpf(p[2])
    print('perturbed:', pert)
c = [mpmath.fsum(r) for r in Am]
print('tableau %s: %d stages, %d digits, series to h^%d; max|a| %s, max|b| %s' % (fn.split('/')[-1], s, dps, N, mpmath.nstr(max(abs(x) for r in Am for x in r), 4), mpmath.nstr(max(map(abs, bv)), 4)), flush=True)
q = [(j+1)*mpmath.fsum(bi*ci**j for bi, ci in zip(bv, c))-1 for j in range(N)]
print('(j+1) b c^j - 1: max over j = 0..%d: %s;  j = %d: %s' % (N-2, mpmath.nstr(max(abs(t) for t in q[:N-1]), 3), N-1, mpmath.nstr(q[N-1], 12)), flush=True)
# truncated power series: lists of length N+1
def smul(x, y): return [mpmath.fsum(x[k]*y[n-k] for k in range(n+1)) for n in range(N+1)]
def sexp(x):
    E = [mpmath.exp(x[0])]+[mpf(0)]*N
    for n in range(1, N+1): E[n] = mpmath.fsum(k*x[k]*E[n-k] for k in range(1, n+1))/n
    return E
def lincomb(cs, xs): return [mpmath.fsum(cc*x[n] for cc, x in zip(cs, xs)) for n in range(N+1)]
for spec in systems.split(','):
    seed, m = map(int, spec.split(':')); g = random.Random(seed)
    R = lambda: mpf(g.randint(-500, 500))/1000
    cc = [R() for _ in range(m)]; B = [[R() for _ in range(m)] for _ in range(m)]
    pairs = [(j, k) for j in range(m) for k in range(j, m)]; Qc = [[R() for _ in pairs] for _ in range(m)]
    Dc = [R() for _ in range(m)]; L = [[R() for _ in range(m)] for _ in range(m)]; y0 = [R() for _ in range(m)]
    def f(Y):
        P = [smul(Y[j], Y[k]) for j, k in pairs]; out = []
        for i in range(m):
            ex = sexp(lincomb(L[i], Y)); lin_ = lincomb(B[i]+Qc[i]+[Dc[i]], Y+P+[ex]); lin_[0] += cc[i]; out.append(lin_)
        return out
    def hint(F):                                       # h * F  (shift), as the increment of a stage
        return [[mpf(0)]+x[:N] for x in F]
    Y = [[y0[i]]+[mpf(0)]*N for i in range(m)]         # exact flow by Picard iteration: Y <- y0 + int f(Y)
    for it in range(N+1):
        Fy = f(Y); Y = [[y0[i]]+[Fy[i][n-1]/n for n in range(1, N+1)] for i in range(m)]
    K = []
    for i in range(s):
        Yi = [[y0[r]]+[mpf(0)]*N for r in range(m)]
        for j in range(i):
            if Am[i][j] != 0:
                for r in range(m): Yi[r] = [u+Am[i][j]*v for u, v in zip(Yi[r], K[j][r])]
        K.append(hint(f(Yi)))
    y1 = [[y0[r]]+[mpf(0)]*N for r in range(m)]
    for j in range(s):
        for r in range(m): y1[r] = [u+bv[j]*v for u, v in zip(y1[r], K[j][r])]
    rel = []
    for n in range(1, N+1):
        dif = max(abs(y1[r][n]-Y[r][n]) for r in range(m)); sc = max(abs(Y[r][n]) for r in range(m)); rel.append(dif/sc)
    print('system seed %d, m = %d: relative defect of the coefficient of h^q: max over q = 1..%d: %s;  q = %d: %s  [%.0f s]' % (seed, m, N-1, mpmath.nstr(max(rel[:N-1]), 3), N, mpmath.nstr(rel[N-1], 3), time.time()-T0), flush=True)
    print('   per q:', ' '.join('%d:%s' % (n+1, mpmath.nstr(r, 2)) for n, r in enumerate(rel)), flush=True)
