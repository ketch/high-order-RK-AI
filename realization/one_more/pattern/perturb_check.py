"""Second, separate test of the two tableaux: (a) row sums, explicitness; (b) the differential equation itself: for random polynomial matrices M(t) (2x2, degree 3)
the step of y' = h M(t) y is compared with the exact series in h, exactly as power series in h (Fractions replaced by 2^400 integers).  python3 perturb_check.py file p"""
import sys, random
from fractions import Fraction as Fr
B = 400; ONE = 1 << B; a, b = {}, {}
def rd(t): q = Fr(t); return (q.numerator*ONE)//q.denominator
for l in open(sys.argv[1]):
    w = l.split()
    if w and w[0] == 'a': a[int(w[1]), int(w[2])] = rd(w[3])
    elif w and w[0] == 'b': b[int(w[1])] = rd(w[2])
p = int(sys.argv[2]); n = max(b); c = [0]+[sum(a[i, j] for j in range(1, i)) for i in range(1, n+1)]; N = p+2
for seed in (1, 2):
    R = random.Random(seed); M = [[[R.randint(-3, 3) for _ in range(2)] for _ in range(2)] for _ in range(4)]       # y' = M(t) y, t = h s: h M_d (h s)^d
    y0 = [1, 2]
    # exact: y = sum y_m t^m
    Y = [[Fr(x) for x in y0]]
    for m in range(1, N): Y.append([sum(Fr(M[d][r][q])*Y[m-1-d][q] for d in range(min(4, m)) for q in range(2))/m for r in range(2)])
    # stages: series in h, coefficient m
    K = {}
    for i in range(1, n+1):
        U = [[ONE*y0[0], ONE*y0[1]]]+[[sum(a[i, j]*K[j][m][r] for j in range(1, i)) >> B for r in range(2)] for m in range(1, N)]
        cp = [ONE]; [cp.append((cp[-1]*c[i]) >> B) for _ in range(3)]
        K[i] = [[0, 0]]+[[sum(M[d][r][q]*((cp[d]*U[m-1-d][q]) >> B) for d in range(min(4, m)) for q in range(2)) for r in range(2)] for m in range(1, N)]
    err = [max(abs((sum(b[i]*K[i][m][r] for i in range(1, n+1)) >> B)-rd(Y[m][r])) for r in range(2))/ONE for m in range(1, N)]
    print('seed', seed, 'error in h^m, m = 1..%d:' % (N-1), ' '.join('%.0e' % e for e in err))
