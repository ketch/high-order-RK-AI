"""Section 3. Exact check (rationals) that the 2p-1 stage (implicit) tableau built from evaluation at 2p-1 points has
caterpillar weights exact through weight p and ZERO above p, for all letters x_0..x_{p-1}; the tableau attains the lower bound
2p-1 = rank of K[t]/(t^p). Also checks the structure tensor of the minimal realization. python3 truncated_algebra.py"""
from fractions import Fraction as Q
import itertools, sympy as sp
def tableau(p):
    N = 2*p - 1; th = [Q(i, N - 1) if N > 1 else Q(0) for i in range(N)]
    V = sp.Matrix(N, N, lambda i, j: sp.Rational(th[i].numerator, th[i].denominator)**j if j else 1)
    W = V.inv(); w = [[Q(int(W[m, j].p), int(W[m, j].q)) for j in range(N)] for m in range(N)]  # coefficient m of interpolant
    A = [[sum((th[i]**(m+1) * w[m][j] / (m+1) for m in range(p-1)), Q(0)) for j in range(N)] for i in range(N)]
    b = [sum(w[m][j] / (m+1) for m in range(p)) for j in range(N)]
    return A, b, th
for p in range(2, 6):
    A, b, c = tableau(p); N = len(c)
    assert all(sum(A[i]) == c[i] for i in range(N))
    cnt = [0, 0]; ml = p + 1                                   # words of up to p+1 letters, every letter x_0..x_{p-1}
    level = [([Q(1)]*N, Q(1), 0)]                              # (A u, exact value so far, weight)
    for r in range(1, ml + 1):
        new = []
        for v, e, g in level:
            for k in range(p):
                u = [c[i]**k * v[i] if k else v[i] for i in range(N)]; gg = g + k + 1
                ee = e / gg if gg <= p else Q(0)
                assert sum(x*y for x, y in zip(b, u)) == ee; cnt[gg > p] += 1
                new.append(([sum(A[i][j]*u[j] for j in range(N)) for i in range(N)], ee, gg))
        # all words of weight > p that extend a zero word stay zero only if checked; keep everything while small
        level = new if len(new) < 4000 else [x for x in new if x[2] <= p + 1]
    print('p=%d: %d stages, %d words of weight <= p exact, %d words of weight > p vanish' % (p, N, cnt[0], cnt[1]))
