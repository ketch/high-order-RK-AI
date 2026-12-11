"""Order test of an explicit RK tableau on actual ODEs, in mpmath.
Usage: python3 ode_test.py FILE STAGES PREC_BITS [ROUND_DIGITS [PROBLEMS]]   (PROBLEMS e.g. 1,2 (default) or 3)
FILE: lines "a i j value" and "b i value" (1-based); c = A 1 (row sums).
ROUND_DIGITS (optional): round every coefficient to that many significant decimal digits first
(to see where the precision of the coefficients starts to limit the errors).

Test problems: manufactured solutions in R^3. For a nonlinear map g(t, y) and a known curve phi(t),
  y' = f(t, y) = g(t, y) - g(t, phi(t)) + phi'(t),   y(t0) = phi(t0),
has the exact solution y = phi. The problems are nonautonomous and g has generic (nonzero) derivatives of
all orders, so all elementary differentials enter the error.
  P1: g(y) = (sin y2 + y1 y3/2, exp(y1/2) - y3^2/3 + y1 y2/2, y2/(1+y1^2) - y3/2 + y1 y2 y3/5),
      phi(t) = (sin t + t/3, cos(2t)/2, exp(t/3)); t enters f only through phi.
  P2: g(t, y) = (cos(t y2) - y1 y3, y1/(2 + sin(y3 + t)) + y2^2/4, exp(-y1 y2/3) + t y3/2),
      phi(t) = (exp(-t) cos t, log(2 + t), 1/(1 + t^2)).
  P3 (linear in y, nonautonomous): g(t, y) = M(t) y with M(t) = M0 + t M1 + sin(t) M2 (fixed 3x3 matrices below,
      not commuting), phi as in P1. Only the elementary differentials of linear problems are nonzero, i.e. the
      conditions b w 1 for words w in A and C (the "caterpillar" conditions).
Local test: one step of size h = 2^-1 .. 2^-11 from t0 = 1/4, y = phi(t0); error = max norm of y1 - phi(t0 + h).
Global test: N = 2, 4, ..., 1024 steps of size h = 1/N on [0, 1]; error at t = 1.
Fail-fast guard: if a stage value exceeds 1e3 in max norm, the step is abandoned and reported as "stage blowup"
(for h >= 1/8 the stage values of this tableau grow to 1e4-1e13 and nested exp() would never finish).
Observed order = log2(E(h)/E(h/2)). For a method of order exactly p: about p+1 (local), p (global).
"""
import sys, time
from mpmath import mp, mpf, sin, cos, exp, log, nstr, fdot

FILE, n, PREC = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
ROUND = int(sys.argv[4]) if len(sys.argv) > 4 else 0
PROBS = [int(x) for x in sys.argv[5].split(',')] if len(sys.argv) > 5 else [1, 2]
mp.prec = PREC

def num(s):
    x = mpf(s)
    return mpf(nstr(x, ROUND, strip_zeros=False)) if ROUND else x

rows = [dict() for _ in range(n)]; b = [mpf(0)] * n; seen_b = set()
for l in open(FILE):
    w = l.split()
    if not w or w[0][0] == '#': continue
    if w[0] == 'a':
        i, j = int(w[1]) - 1, int(w[2]) - 1
        assert 0 <= j < i < n, ('not strictly lower triangular', i + 1, j + 1)
        assert j not in rows[i], 'duplicate entry'
        rows[i][j] = num(w[3])
    else:
        assert w[0] == 'b' and len(w) == 3
        k = int(w[1]) - 1; assert 0 <= k < n and k not in seen_b; seen_b.add(k)
        b[k] = num(w[2])
A = [(list(r.keys()), list(r.values())) for r in rows]
c = [mp.fsum(v) for _, v in A]

def make(prob):
    if prob == 1:
        phi = lambda t: [sin(t) + t/3, cos(2*t)/2, exp(t/3)]
        dphi = lambda t: [cos(t) + mpf(1)/3, -sin(2*t), exp(t/3)/3]
        g = lambda t, y: [sin(y[1]) + y[0]*y[2]/2, exp(y[0]/2) - y[2]**2/3 + y[0]*y[1]/2,
                          y[1]/(1 + y[0]**2) - y[2]/2 + y[0]*y[1]*y[2]/5]
    elif prob == 3:
        M0 = [[-1, 2, 0], [-2, -1, 1], [1, 0, -2]]; M1 = [[0, 1, -1], [1, 0, 2], [-1, 1, 0]]
        M2 = [[2, 0, 1], [0, -1, -2], [1, 2, 0]]
        phi = lambda t: [sin(t) + t/3, cos(2*t)/2, exp(t/3)]
        dphi = lambda t: [cos(t) + mpf(1)/3, -sin(2*t), exp(t/3)/3]
        def g(t, y):
            st = sin(t)
            return [mp.fsum((M0[r][q] + t*M1[r][q] + st*M2[r][q])*y[q] for q in range(3)) for r in range(3)]
    else:
        phi = lambda t: [exp(-t)*cos(t), log(2 + t), 1/(1 + t**2)]
        dphi = lambda t: [-exp(-t)*(cos(t) + sin(t)), 1/(2 + t), -2*t/(1 + t**2)**2]
        g = lambda t, y: [cos(t*y[1]) - y[0]*y[2], y[0]/(2 + sin(y[2] + t)) + y[1]**2/4,
                          exp(-y[0]*y[1]/3) + t*y[2]/2]
    def f(t, y):
        gy, gp, dp = g(t, y), g(t, phi(t)), dphi(t)
        return [gy[a] - gp[a] + dp[a] for a in range(3)]
    return phi, f

class Blowup(Exception): pass

def step(f, t, y, h):
    K = []
    for i in range(n):
        J, a = A[i]
        Y = [y[q] + h*fdot(a, [K[j][q] for j in J]) if J else y[q] for q in range(3)]
        if max(abs(x) for x in Y) > 1000: raise Blowup(i + 1)
        K.append(f(t + c[i]*h, Y))
    return [y[q] + h*fdot(b, [k[q] for k in K]) for q in range(3)]

def err(y, z):
    return max(abs(y[q] - z[q]) for q in range(3))

print('file', FILE.split('/')[-1], 'stages', n, 'prec bits', PREC, 'coefficient rounding',
      ROUND if ROUND else 'none (as stored)')
print('c range [%s, %s]' % (nstr(min(c), 6), nstr(max(c), 6)), 'max|a|', nstr(max(abs(x) for _, v in A for x in v), 3),
      'max|b|', nstr(max(abs(x) for x in b), 3), 'sum b - 1', nstr(mp.fsum(b) - 1, 3))
T0 = time.time()
for prob in PROBS:
    phi, f = make(prob)
    print('\nproblem P%d, local error (one step from t0 = 1/4)' % prob)
    print('   h            error        log2 ratio')
    t0 = mpf(1)/4; prev = None
    for k in range(11):
        h = mpf(2)**(-1 - k)
        try: e = err(step(f, t0, phi(t0), h), phi(t0 + h))
        except Blowup as x:
            print('   2^-%d  stage blowup (|Y| > 1e3) at stage %s' % (k + 1, x), flush=True); prev = None; continue
        print('   2^-%d  %12s  %s' % (k + 1, nstr(e, 4), nstr(log(prev/e, 2), 5) if prev else ''), flush=True)
        prev = e
    print('problem P%d, global error at t = 1 (N steps of 1/N from t = 0)' % prob)
    print('   N            error        log2 ratio')
    prev = None
    for N in (2, 4, 8, 16, 32, 64, 128, 256, 512, 1024):
        h = mpf(1)/N; y = phi(mpf(0))
        try:
            for s in range(N): y = step(f, s*h, y, h)
        except Blowup as x:
            print('   %4d  stage blowup (|Y| > 1e3) at stage %s of step %d' % (N, x, s + 1), flush=True); prev = None; continue
        e = err(y, phi(mpf(1)))
        print('   %4d  %12s  %s' % (N, nstr(e, 4), nstr(log(prev/e, 2), 5) if prev else ''), flush=True)
        prev = e
print('\ntime %.0f s' % (time.time() - T0))
