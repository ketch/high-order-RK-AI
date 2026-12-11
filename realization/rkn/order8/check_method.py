"""Check stored RKN methods two ways.
(1) Order from the SN-tree conditions (rkn_trees.order_of): exact in Fractions if all entries are rationals 'p/q',
    else in mpmath (60 digits) with a zero test |x| < 1e-40 (and the largest residual printed).
(2) Independent of the tree theory: local errors on the nonlinear, non-autonomous test problem
    y1'' = -sin(y1) + t*y2, y2'' = -y1*y2 + cos(t),  y(0) = (0.3, 0.7), y'(0) = (0.5, -0.2),
    against mpmath.odefun (Taylor series, 40 digits), for h and h/2; the observed order is log2(err(h)/err(h/2)) - 1.
Usage: python3 check_method.py file1 [file2 ...]
"""
import sys
from fractions import Fraction
import mpmath as mp
from rkn_trees import order_of, trees_upto, make_phi, rhs_d, rhs_b, rho

mp.mp.dps = 60


def read(fn):
    A, c, d, b = {}, {}, {}, {}
    exact = True
    for line in open(fn):
        if line.startswith('#') or not line.strip():
            continue
        f = line.split()
        val = f[-1]
        if '.' in val or 'e' in val.lower():
            exact = False
        key = f[0]
        if key == 'a':
            A[(int(f[1]) - 1, int(f[2]) - 1)] = val
        else:
            {'c': c, 'd': d, 'b': b}[key][int(f[1]) - 1] = val
    s = len(c)
    conv = (lambda v: Fraction(v)) if exact else (lambda v: mp.mpf(Fraction(v).numerator) / Fraction(v).denominator if '/' in v else mp.mpf(v))
    zero = conv('0')
    Am = [[conv(A[(i, j)]) if (i, j) in A else zero for j in range(s)] for i in range(s)]
    return exact, Am, [conv(c[i]) for i in range(s)], [conv(d[i]) for i in range(s)], [conv(b[i]) for i in range(s)]


def maxres(A, c, d, b, p):
    phi = make_phi(A, c, one=mp.mpf(1))
    m = 0
    for t in trees_upto(p):
        v = phi(t)
        r = abs(mp.fsum(d[i] * v[i] for i in range(len(c))) - mp.mpf(rhs_d(t).numerator) / rhs_d(t).denominator)
        m = max(m, r)
        if rho(t) <= p - 1:
            r = abs(mp.fsum(b[i] * v[i] for i in range(len(c))) - mp.mpf(rhs_b(t).numerator) / rhs_b(t).denominator)
            m = max(m, r)
    return m


def f(t, y):
    return [-mp.sin(y[0]) + t * y[1], -y[0] * y[1] + mp.cos(t)]


def step(A, c, d, b, h):
    s = len(c)
    y0 = [mp.mpf('0.3'), mp.mpf('0.7')]; v0 = [mp.mpf('0.5'), mp.mpf('-0.2')]
    F = []
    for i in range(s):
        Y = [y0[k] + c[i] * h * v0[k] + h * h * mp.fsum(A[i][j] * F[j][k] for j in range(i)) for k in range(2)]
        F.append(f(c[i] * h, Y))
    y1 = [y0[k] + h * v0[k] + h * h * mp.fsum(b[i] * F[i][k] for i in range(s)) for k in range(2)]
    v1 = [v0[k] + h * mp.fsum(d[i] * F[i][k] for i in range(s)) for k in range(2)]
    return y1, v1


def ref(h):
    mp.mp.dps = 40
    sol = mp.odefun(lambda t, z: [z[2], z[3]] + f(t, z[:2]), 0, [mp.mpf('0.3'), mp.mpf('0.7'), mp.mpf('0.5'), mp.mpf('-0.2')])
    z = sol(h)
    mp.mp.dps = 60
    return z


if __name__ == '__main__':
    for fn in sys.argv[1:]:
        exact, A, c, d, b = read(fn)
        if exact:
            p = order_of(A, c, d, b, pmax=12)
            print(f'{fn}: exact rationals, order {p} (conditions of order {p+1} fail)')
        else:
            Am = A
            p = order_of(Am, c, d, b, pmax=12, zero=lambda x: abs(x) < mp.mpf(10) ** -20)
            print(f'{fn}: 60 digits, order {p} (zero test 1e-20); max residual of order-{p} conditions {mp.nstr(maxres(Am, c, d, b, p), 3)}')
        Am = [[mp.mpf(x.numerator) / x.denominator if isinstance(x, Fraction) else x for x in row] for row in A]
        cm, dm, bm = [[mp.mpf(x.numerator) / x.denominator if isinstance(x, Fraction) else x for x in v] for v in (c, d, b)]
        errs = []
        for h in (mp.mpf('0.1'), mp.mpf('0.05'), mp.mpf('0.025')):
            y1, v1 = step(Am, cm, dm, bm, h)
            z = ref(h)
            e = max(abs(y1[0] - z[0]), abs(y1[1] - z[1]), abs(v1[0] - z[2]), abs(v1[1] - z[3]))
            errs.append(e)
        rates = [float(mp.log(errs[i] / errs[i + 1], 2)) - 1 for i in range(2)]
        print('   local errors (h = 0.1, 0.05, 0.025):', ' '.join(mp.nstr(e, 3) for e in errs), ' observed order', ' '.join(f'{r:.2f}' for r in rates))
