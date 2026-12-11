"""Power-series test of an explicit Runge-Kutta tableau (checker B, own code): the method applied to y' = f(y) on random nonlinear
systems in dimension 3, as truncated power series in h, compared with the Taylor series of the exact solution (Picard iteration).
The coefficient of h^k of the difference is a combination of the order conditions of the trees of order k with the elementary
differentials of f as weights; f contains polynomial terms and reciprocals of linear and quadratic forms, so derivatives of every
order occur (vertices with any number of children).  This tests one random combination of the conditions per order and system [N].

usage: python3 -B series30.py TABLEAU.txt DIGITS P [systems] [perturb=i,j,eps]
  TABLEAU.txt: lines 'a i j value' and 'b i value' (1-based), '#' comments;  P: claimed order (orders 1..P+1 are reported)
"""
import sys, random, time
import mpmath as mp
T0 = time.time()
TF, DIG, P = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); NS = int(([t for t in sys.argv[4:] if t.isdigit()] or ['3'])[0])
PERT = [t[8:] for t in sys.argv[4:] if t.startswith('perturb=')]
mp.mp.dps = DIG; D = P+1
A = {}; b = {}
for line in open(TF):
    t = line.split()
    if not t or t[0].startswith('#'): continue
    if t[0] == 'a': A[(int(t[1]), int(t[2]))] = mp.mpf(t[3])
    elif t[0] == 'b': b[int(t[1])] = mp.mpf(t[2])
s = max(b); assert all(1 <= j < i <= s for i, j in A), 'not explicit'
if PERT:
    i, j, eps = PERT[0].split(','); i, j = int(i), int(j)
    if j == 0: b[i] += mp.mpf(eps)
    else: A[(i, j)] = A.get((i, j), mp.mpf(0))+mp.mpf(eps)
    print('NEGATIVE CONTROL: %s + %s' % ('b_%d' % i if j == 0 else 'a_%d,%d' % (i, j), eps))
rows = {i: [(j, A[(i, j)]) for j in range(1, i) if (i, j) in A] for i in range(1, s+1)}
def mul(p, q): return [mp.fsum(p[i]*q[k-i] for i in range(k+1)) for k in range(D+1)]
def add(*ps): return [mp.fsum(p[k] for p in ps) for k in range(D+1)]
def sc(c, p): return [c*t for t in p]
def recip(p):
    out = [1/p[0]]
    for k in range(1, D+1): out.append(-mp.fsum(p[i]*out[k-i] for i in range(1, k+1))/p[0])
    return out
def const(c): return [mp.mpf(c)]+[mp.mpf(0)]*D
def shift(p): return [mp.mpf(0)]+p[:D]                     # multiplication by h
def make_f(seed):
    g = random.Random(seed); c = [mp.mpf(g.randint(-9, 9))/g.randint(3, 11) for _ in range(14)]
    def f(y):
        y1, y2, y3 = y
        f1 = add(const(c[0]), sc(c[1], mul(y2, y3)), sc(c[2], mul(y1, y1)), sc(c[3], recip(add(const(2), sc(c[4], y1), sc(c[5], y3)))))
        f2 = add(sc(c[6], y2), recip(add(const(3), sc(c[7], mul(y1, y3)), sc(c[8], y2))), sc(c[9], mul(mul(y1, y2), y3)))
        f3 = add(const(c[10]), sc(c[11], mul(y1, y2)), recip(add(const(2), sc(c[12], mul(y3, y3)), sc(c[13], y1))))
        return [f1, f2, f3]
    y0 = [mp.mpf(g.randint(-5, 5))/7 for _ in range(3)]
    return f, y0
print('tableau %s: %d stages, explicit; %d digits; max|a| %s, max|b| %s' % (TF, s, DIG, mp.nstr(max(abs(v) for v in A.values()), 3), mp.nstr(max(abs(v) for v in b.values()), 3)), flush=True)
for sysno in range(1, NS+1):
    f, y0 = make_f(1000+sysno); Y0 = [const(v) for v in y0]
    y = [list(v) for v in Y0]
    for _ in range(D+1):                                      # Picard: y = y0 + int_0^h f(y), one more correct coefficient per sweep
        fy = f(y); y = [[y0[r]]+[fy[r][k]/(k+1) for k in range(D)] for r in range(3)]
    K = {}
    for i in range(1, s+1):
        Yi = [add(Y0[r], shift(add(*([sc(a, K[j][r]) for j, a in rows[i]] or [const(0)])))) for r in range(3)]; K[i] = f(Yi)
    y1 = [add(Y0[r], shift(add(*[sc(b[i], K[i][r]) for i in range(1, s+1)]))) for r in range(3)]
    rel = []
    for k in range(1, D+1):
        num = max(abs(y1[r][k]-y[r][k]) for r in range(3)); den = max(abs(y[r][k]) for r in range(3))
        rel.append(num/den if den else num)
    first = next((k for k in range(1, D+1) if rel[k-1] > mp.mpf(10)**(-DIG//3)), None)
    print('system %d: relative defects of the coefficients of h^1..h^%d: %s' % (sysno, D, ' '.join(mp.nstr(t, 2) for t in rel)))
    print('   orders 1..%d: largest %s;  first order with a defect above 1e-%d: %s  [%.0f s]' % (P, mp.nstr(max(rel[:P]), 3), DIG//3, first, time.time()-T0), flush=True)
