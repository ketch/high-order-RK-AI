"""Are ALL caterpillar (word) conditions necessary for order p on linear problems y'' = M(t) y?

For a linear test problem the coefficient of h^q of y1' - y'(h) is a linear function of the d-residuals of the trees
of order q, and only caterpillar trees can contribute (f_yy = 0).  We fit this map L (per problem) from random
methods, check that the fit is exact (so non-caterpillar trees indeed do not contribute), stack the maps of several
random linear problems, and compute the rank.  Rank = number of caterpillars of order q means: a method whose error
vanishes on all linear problems satisfies every word condition of that order.  Same for y1 - y(h) and b-residuals.
"""
import sys, random
import mpmath as mp
from fractions import Fraction as Fr
import rknb

mp.mp.dps = 60

class LinProblem(rknb.Problem):
    """y'' = M(t) y with M(t) a random m x m matrix polynomial of degree D in t."""
    def __init__(self, m, D, seed):
        rnd = random.Random(seed)
        R = lambda: mp.mpf(rnd.randint(-20, 20)) / 20
        self.m = m
        self.M = [[[R() for _ in range(D + 1)] for _ in range(m)] for _ in range(m)]
        self.t0 = R(); self.y0 = [R() for _ in range(m)]; self.v0 = [R() for _ in range(m)]

    def f_series(self, tser, Y, N):
        out = []
        for r in range(self.m):
            acc = [mp.mpf(0)] * (N + 1)
            for col in range(self.m):
                # M_rc(t(h)) as a series: Horner in the series tser
                coeffs = self.M[r][col]
                Ms = [mp.mpf(0)] * (N + 1)
                for a in reversed(coeffs):
                    Ms = rknb.smul(Ms, tser, N)
                    Ms[0] += a
                prod = rknb.smul(Ms, Y[col], N)
                acc = [x + y for x, y in zip(acc, prod)]
            out.append(acc)
        return out

qmax = int(sys.argv[1]) if len(sys.argv) > 1 else 7
s = 8
rnd = random.Random(5)
def rmethod():
    R = lambda: Fr(rnd.randint(-30, 30), 20)
    A = [[R() if j < i else Fr(0) for j in range(s)] for i in range(s)]
    return A, [R() for _ in range(s)], [R() for _ in range(s)], [R() for _ in range(s)]
cv = lambda v: [mp.mpf(x.numerator) / x.denominator for x in v]

probs = [LinProblem(3, 7, 1000 + k) for k in range(10)]
for q in range(1, qmax + 1):
    td = rknb.trees_of_order(q)
    tb = rknb.trees_of_order(q - 1) if q >= 2 else []
    ncat_d = sum(rknb.is_caterpillar(u) for u in td)
    ncat_b = sum(rknb.is_caterpillar(u) for u in tb)
    M = max(len(td), len(tb)) + 12
    meths = [rmethod() for _ in range(M)]
    Xd, Xb = [], []
    for (A, c, d, b) in meths:
        memo = {}
        Xd.append([sum(x * y for x, y in zip(d, rknb.Phi(u, A, c, memo))) - rknb.gam_d(u) for u in td])
        Xb.append([sum(x * y for x, y in zip(b, rknb.Phi(u, A, c, memo))) - rknb.gam_b(u) for u in tb])
    Ld, Lb, worst = [], [], mp.mpf(0)
    for pr in probs:
        Ed, Eb = [], []
        for (A, c, d, b) in meths:
            ey, ev = rknb.taylor_errors(pr, [cv(r) for r in A], cv(c), cv(d), cv(b), q + 1, vec=True)
            Ed.append(ev[q]); Eb.append(ey[q])
        for X, E, L in ((Xd, Ed, Ld), (Xb, Eb, Lb)):
            if not X[0]:
                continue
            Xm = mp.matrix([cv(row) for row in X])
            for r in range(pr.m):
                e = mp.matrix([E[i][r] for i in range(M)])
                sol, res = mp.qr_solve(Xm, e)
                worst = max(worst, res / max(mp.norm(e), mp.mpf(10) ** -50))
                L.append([sol[j] for j in range(Xm.cols)])
    def rank_and_support(L, trees):
        if not L:
            return 0, True
        Lm = mp.matrix(L)
        sv = mp.svd_r(Lm, compute_uv=False)
        rk = sum(1 for x in sv if x > mp.mpf(10) ** -30 * sv[0])
        # non-caterpillar columns must vanish
        nc = max([abs(Lm[i, j]) for i in range(Lm.rows) for j in range(Lm.cols)
                  if not rknb.is_caterpillar(trees[j])] + [mp.mpf(0)])
        return rk, nc
    rd, ncd = rank_and_support(Ld, td)
    rb, ncb = rank_and_support(Lb, tb)
    print(f"q={q}: fit residual {mp.nstr(worst, 3)}; y'-error: rank {rd} vs {ncat_d} caterpillars "
          f"(max |coef| of non-caterpillars {mp.nstr(ncd, 3)}); y-error: rank {rb} vs {ncat_b} caterpillars "
          f"(non-caterpillars {mp.nstr(ncb, 3)})", flush=True)
