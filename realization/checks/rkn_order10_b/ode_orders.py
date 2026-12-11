"""Checker B: observed local and global orders of stored RKN methods on nonlinear problems y'' = f(t, y),
in mpmath (dps 60). Own code; no tree theory is used here.

Problems (all vector-valued, so that scalar coincidences of elementary differentials cannot hide errors):
  PA  nonautonomous, manufactured exact solution y = (exp(sin t), cos t (1 + t^2/4)) with
      f(t, y) = g(y) + y_e''(t) - g(y_e(t)),  g(y) = (-y1 y2^2, sin(y1) - y2^3/3).
  PB  Kepler, eccentricity 1/2, y(0) = (1/2, 0), y'(0) = (0, sqrt 3); exact solution from Kepler's equation
      E - e sin E = t (mpmath findroot at full precision).
  PC  Henon-Heiles  y1'' = -y1 - 2 y1 y2,  y2'' = -y2 - y1^2 + y2^2,  y(0) = (0.3, -0.2), y'(0) = (0.25, 0.3);
      reference by a Taylor-series integrator (power-series recursion, 70 terms, steps <= 0.05).
  PD  nonautonomous, polynomial:  y1'' = -y1^3 + t y2,  y2'' = -y1 y2 + 1 - t^2/2,  y(0) = (0.5, 1), y'(0) = (0.2, -0.4);
      reference by the same Taylor integrator.
Local test: one step from a point of the exact trajectory with h = h0 / 2^k; error = max over components of y and y';
q_k = log2(e_k / e_(k+1)) should tend to p + 1.  Global test: N0 2^k steps over [0, T]; observed order log2 ratio -> p.
Usage: python3 ode_orders.py method1.txt [method2.txt ...] [--glob levels (default 6)]
"""
import sys
import mpmath as mp
from fractions import Fraction
from rknlib import read

mp.mp.dps = 60


def to_mp(x):
    return mp.mpf(x.numerator) / x.denominator


def load(fn):
    A, c, d, b = read(fn)
    return ([[to_mp(x) for x in row] for row in A], [to_mp(x) for x in c], [to_mp(x) for x in d], [to_mp(x) for x in b])


def rkn_step(meth, f, t, y, v, h):
    A, c, d, b = meth
    s = len(c)
    m = len(y)
    F = []
    for i in range(s):
        Y = [y[k] + c[i] * h * v[k] + h * h * mp.fsum(A[i][j] * F[j][k] for j in range(i)) for k in range(m)]
        F.append(f(t + c[i] * h, Y))
    y1 = [y[k] + h * v[k] + h * h * mp.fsum(b[i] * F[i][k] for i in range(s)) for k in range(m)]
    v1 = [v[k] + h * mp.fsum(d[i] * F[i][k] for i in range(s)) for k in range(m)]
    return y1, v1


# ---------------- PA
def gA(y):
    return [-y[0] * y[1] ** 2, mp.sin(y[0]) - y[1] ** 3 / 3]


def exA(t):
    e = mp.exp(mp.sin(t))
    y = [e, mp.cos(t) * (1 + t * t / 4)]
    v = [mp.cos(t) * e, -mp.sin(t) * (1 + t * t / 4) + mp.cos(t) * t / 2]
    acc = [(mp.cos(t) ** 2 - mp.sin(t)) * e, -mp.cos(t) * (1 + t * t / 4) - t * mp.sin(t) + mp.cos(t) / 2]
    return y, v, acc


def fA(t, y):
    ye, _, acc = exA(t)
    g, ge = gA(y), gA(ye)
    return [g[k] + acc[k] - ge[k] for k in range(2)]


# ---------------- PB
EK = mp.mpf(1) / 2


def exB(t):
    E = mp.findroot(lambda E: E - EK * mp.sin(E) - t, t)
    Ed = 1 / (1 - EK * mp.cos(E))
    q = mp.sqrt(1 - EK ** 2)
    return [mp.cos(E) - EK, q * mp.sin(E)], [-mp.sin(E) * Ed, q * mp.cos(E) * Ed]


def fB(t, y):
    r3 = (y[0] ** 2 + y[1] ** 2) ** mp.mpf(1.5)
    return [-y[0] / r3, -y[1] / r3]


# ---------------- Taylor integrator for polynomial right-hand sides (PC, PD)
# fser(n, tser, Y, aux) returns the n-th Taylor coefficient of f(t(tau), y(tau)) from the coefficients 0..n of y and
# t; aux holds running coefficient lists of intermediate products (each product coefficient is computed once).
def cprod(a, b, n):
    return mp.fsum(a[i] * b[n - i] for i in range(n + 1))


def fC_series(n, t, Y, aux):
    y1, y2 = Y
    for key, (u, v) in (('y1y2', (y1, y2)), ('y1sq', (y1, y1)), ('y2sq', (y2, y2))):
        aux.setdefault(key, []).append(cprod(u, v, n))
    return [-y1[n] - 2 * aux['y1y2'][n], -y2[n] - aux['y1sq'][n] + aux['y2sq'][n]]


def fD_series(n, t, Y, aux):
    y1, y2 = Y
    aux.setdefault('y1sq', []).append(cprod(y1, y1, n))
    aux.setdefault('y1cu', []).append(cprod(aux['y1sq'], y1, n))
    aux.setdefault('ty2', []).append(cprod(t, y2, n))
    aux.setdefault('y1y2', []).append(cprod(y1, y2, n))
    aux.setdefault('tt', []).append(cprod(t, t, n))
    one = 1 if n == 0 else 0
    return [-aux['y1cu'][n] + aux['ty2'][n], -aux['y1y2'][n] + one - aux['tt'][n] / 2]


def fC(t, y):
    return [-y[0] - 2 * y[0] * y[1], -y[1] - y[0] ** 2 + y[1] ** 2]


def fD(t, y):
    return [-y[0] ** 3 + t * y[1], -y[0] * y[1] + 1 - t * t / 2]


NT = 70


def taylor_step(fser, t0, y, v, h):
    """Power series of the solution about t0 (NT terms), evaluated at t0 + h."""
    m = len(y)
    Y = [[y[k], v[k]] + [mp.mpf(0)] * (NT - 2) for k in range(m)]
    tser = [mp.mpf(t0), mp.mpf(1)] + [mp.mpf(0)] * (NT - 2)
    aux = {}
    for n in range(NT - 2):
        F = fser(n, tser, Y, aux)  # uses Y_0..Y_n only
        for k in range(m):
            Y[k][n + 2] = F[k] / ((n + 1) * (n + 2))
    y1 = [mp.polyval(Yk[::-1], h) for Yk in Y]
    v1 = [mp.polyval([(j) * Yk[j] for j in range(NT - 1, 0, -1)], h) for Yk in Y]
    return y1, v1


def taylor_ref(fser, t0, y, v, T, hmax=mp.mpf('0.05')):
    n = int(mp.ceil(abs(T) / hmax))
    h = mp.mpf(T) / n
    t = mp.mpf(t0)
    for _ in range(n):
        y, v = taylor_step(fser, t, y, v, h)
        t += h
    return y, v


def err(y, v, ye, ve):
    return max([abs(y[k] - ye[k]) for k in range(len(y))] + [abs(v[k] - ve[k]) for k in range(len(v))])


def orders(es):
    return ' '.join(f'{float(mp.log(es[k] / es[k + 1], 2)):6.2f}' for k in range(len(es) - 1))


# local tests: (name, f, start (t0, y0, v0), exact-at(t0+h) function)
def local_tests():
    tests = []
    t0 = mp.mpf('0.3')
    y0, v0, _ = exA(t0)
    tests.append(('PA', fA, t0, y0, v0, lambda h: exA(t0 + h)[:2], mp.mpf('0.4')))
    t0B = mp.mpf('0.2')
    yB, vB = exB(t0B)
    tests.append(('PB', fB, t0B, yB, vB, lambda h: exB(t0B + h), mp.mpf('0.4')))
    yC, vC = [mp.mpf('0.3'), mp.mpf('-0.2')], [mp.mpf('0.25'), mp.mpf('0.3')]
    tests.append(('PC', fC, mp.mpf(0), yC, vC, lambda h: taylor_step(fC_series, mp.mpf(0), yC, vC, h), mp.mpf('0.4')))
    yD, vD = [mp.mpf('0.5'), mp.mpf(1)], [mp.mpf('0.2'), mp.mpf('-0.4')]
    t0D = mp.mpf('0.7')
    yD, vD = taylor_ref(fD_series, 0, yD, vD, t0D)  # move to t0 = 0.7 so that t != 0 at the start
    tests.append(('PD', fD, t0D, yD, vD, lambda h: taylor_step(fD_series, t0D, yD, vD, h), mp.mpf('0.4')))
    return tests


def global_tests():
    tests = []
    yA0, vA0, _ = exA(mp.mpf(0))
    TA = mp.mpf(2)
    tests.append(('PA', fA, yA0, vA0, TA, exA(TA)[:2], 4))
    yB0, vB0 = exB(mp.mpf(0))
    TB = 2 * mp.pi
    tests.append(('PB', fB, yB0, vB0, TB, exB(TB), 40))
    yC, vC = [mp.mpf('0.3'), mp.mpf('-0.2')], [mp.mpf('0.25'), mp.mpf('0.3')]
    tests.append(('PC', fC, yC, vC, mp.mpf(5), taylor_ref(fC_series, 0, yC, vC, 5), 5))
    yD, vD = [mp.mpf('0.5'), mp.mpf(1)], [mp.mpf('0.2'), mp.mpf('-0.4')]
    tests.append(('PD', fD, yD, vD, mp.mpf(3), taylor_ref(fD_series, 0, yD, vD, 3), 6))
    return tests


def run(fn, lev_loc=7, lev_glob=6):
    meth = load(fn)
    print('==', fn, 'stages', len(meth[1]))
    for (name, f, t0, y0, v0, exf, h0) in LOC:
        es = []
        for k in range(lev_loc):
            h = h0 / 2 ** k
            y1, v1 = rkn_step(meth, f, t0, y0, v0, h)
            ye, ve = exf(h)
            es.append(err(y1, v1, ye, ve))
        print(f'  local  {name}: h0={mp.nstr(h0, 3)} errors', ' '.join(mp.nstr(e, 3) for e in es))
        print(f'  local  {name}: exponent q_k (-> p+1):', orders(es))
    for (name, f, y0, v0, T, ex, N0) in GLOB:
        es = []
        for k in range(lev_glob):
            N = N0 * 2 ** k
            h = T / N
            y, v, t = y0, v0, mp.mpf(0)
            for n in range(N):
                y, v = rkn_step(meth, f, t, y, v, h)
                t = h * (n + 1)
            es.append(err(y, v, ex[0], ex[1]))
        print(f'  global {name}: T={mp.nstr(T, 4)} N0={N0} errors', ' '.join(mp.nstr(e, 3) for e in es))
        print(f'  global {name}: observed order (-> p):', orders(es))
    sys.stdout.flush()


if __name__ == '__main__':
    LOC = local_tests()
    GLOB = global_tests()
    # sanity of references: Taylor reference against itself with half the step
    yC, vC = [mp.mpf('0.3'), mp.mpf('-0.2')], [mp.mpf('0.25'), mp.mpf('0.3')]
    r1 = taylor_ref(fC_series, 0, yC, vC, 5)
    r2 = taylor_ref(fC_series, 0, yC, vC, 5, hmax=mp.mpf('0.025'))
    print('reference check PC (step 0.05 vs 0.025):', mp.nstr(err(r1[0], r1[1], r2[0], r2[1]), 3))
    yD, vD = [mp.mpf('0.5'), mp.mpf(1)], [mp.mpf('0.2'), mp.mpf('-0.4')]
    r1 = taylor_ref(fD_series, 0, yD, vD, 3)
    r2 = taylor_ref(fD_series, 0, yD, vD, 3, hmax=mp.mpf('0.025'))
    print('reference check PD (step 0.05 vs 0.025):', mp.nstr(err(r1[0], r1[1], r2[0], r2[1]), 3))
    # PA: residual of the manufactured problem (f(t, y_e) - y_e'') must vanish
    for tt in ['0', '0.7', '1.9']:
        ye, ve, acc = exA(mp.mpf(tt))
        print('PA check at t =', tt, mp.nstr(max(abs(a - b) for a, b in zip(fA(mp.mpf(tt), ye), acc)), 3))
    # PB: energy and the ODE residual by numerical differentiation of the exact solution
    tt = mp.mpf('1.3')
    acc = [mp.diff(lambda s: exB(s)[0][k], tt, 2) for k in range(2)]
    print('PB check (y_e\'\' - f):', mp.nstr(max(abs(acc[k] - fB(tt, exB(tt)[0])[k]) for k in range(2)), 3))
    vel = [mp.diff(lambda s: exB(s)[0][k], tt) for k in range(2)]
    print('PB check (d/dt y_e - v_e):', mp.nstr(max(abs(vel[k] - exB(tt)[1][k]) for k in range(2)), 3))
    lev_glob = int(sys.argv[sys.argv.index('--glob') + 1]) if '--glob' in sys.argv else 6
    files = [a for k, a in enumerate(sys.argv[1:], 1) if not a.startswith('--') and sys.argv[k - 1] != '--glob']
    for fn in files:
        run(fn, lev_glob=lev_glob)
