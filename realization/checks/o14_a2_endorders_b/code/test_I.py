"""Line test of the transcription of I: along random rational lines S = S0 + lam*S1 in moment space,
Res_{7,12}(F,B) must be divisible by Res_{3,3}(D,E)^3 J4^15 with a quotient of degree exactly 69
(interior/end_checks/README.md).  Exact: values at 202 rational points, exact interpolation, exact division."""
import random, sys
from fractions import Fraction as Fr
import flint
from cuts import I_parts, sylvester

Q = flint.fmpq


class RQ:
    @staticmethod
    def zero(): return Q(0)
    @staticmethod
    def one(): return Q(1)
    @staticmethod
    def sc(x, q): return x * Q(q.numerator, q.denominator)


def parts_at(S):
    F, Bq, D, E, J4 = I_parts(S, RQ)
    res = flint.fmpq_mat(sylvester(F, Bq, 7, 12, RQ)).det()
    rde = flint.fmpq_mat(sylvester(D, E, 3, 3, RQ)).det()
    return res, rde, J4, len(F) - 1, len(Bq) - 1, len(D) - 1, len(E) - 1


def interp(xs, ys):
    # Lagrange via Newton divided differences, exact
    n = len(xs)
    c = list(ys)
    for j in range(1, n):
        for i in range(n - 1, j - 1, -1):
            c[i] = (c[i] - c[i - 1]) / (xs[i] - xs[i - j])
    p = flint.fmpq_poly([c[-1]])
    X = flint.fmpq_poly([0, 1])
    for i in range(n - 2, -1, -1):
        p = p * (X - xs[i]) + c[i]
    return p


random.seed(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
for trial in range(2):
    S0 = {i: Q(random.randint(-9, 9), random.randint(1, 5)) for i in range(1, 8)}
    S1 = {i: Q(random.randint(-9, 9), random.randint(1, 5)) for i in range(1, 8)}
    xs = [Q(k) for k in range(202)]
    vals = [parts_at({i: S0[i] + x * S1[i] for i in range(1, 8)}) for x in xs]
    print('formal degree checks (F,B,D,E):', vals[0][3:])
    pr = interp(xs, [v[0] for v in vals])
    pd = interp(xs[:25], [v[1] for v in vals[:25]])
    pj = interp(xs[:5], [v[2] for v in vals[:5]])
    # degree checks at extra points
    assert all(pd(xs[k]) == vals[k][1] for k in range(25, 40))
    assert all(pj(xs[k]) == vals[k][2] for k in range(5, 20))
    den = pd ** 3 * pj ** 15
    qq, rr = divmod(pr, den)
    print('trial', trial, 'deg Res(F,B) =', pr.degree(), 'deg Res(D,E) =', pd.degree(), 'deg J4 =', pj.degree(),
          'remainder zero:', rr.is_zero(), 'quotient degree:', qq.degree())
    for VAR in ('U1', 'G2'):
     # negative control: a mis-transcribed circuit (U without its factor 2) must break the divisibility
     def parts_bad(S):
         F, Bq, D, E, J4 = I_parts(S, RQ, variant=VAR)
         return (flint.fmpq_mat(sylvester(F, Bq, 7, 12, RQ)).det(), flint.fmpq_mat(sylvester(D, E, 3, 3, RQ)).det(), J4)
     vb = [parts_bad({i: S0[i] + x * S1[i] for i in range(1, 8)}) for x in xs]
     prb = interp(xs, [v[0] for v in vb]); pdb = interp(xs[:25], [v[1] for v in vb[:25]]); pjb = interp(xs[:5], [v[2] for v in vb[:5]])
     print('   variant', VAR, '(U1: U without factor 2; G2: H_j = S_{j+1} - 2G S_j): remainder zero:', divmod(prb, pdb ** 3 * pjb ** 15)[1].is_zero())
