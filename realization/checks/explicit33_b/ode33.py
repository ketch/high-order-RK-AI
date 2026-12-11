"""Order test of an explicit RK tableau on ODEs with known exact solutions, in mpmath (checker B, realization/explicit33).
Usage: python3 ode33.py FILE STAGES PREC_BITS ROUND_DIGITS PROBLEMS     (ROUND_DIGITS 0 = coefficients as stored; PROBLEMS e.g. L,R,K)
FILE: lines "a i j value", "b i value" (1-based); c = A 1. ROUND_DIGITS > 0 rounds every coefficient to that many
significant digits first (to see where the stored digits limit the error).

Problems (all different from the ones used by the order-32 checks):
  L  linear, nonautonomous, 2x2: y' = M(t) y with M(t) = cos(t) [[0,-1],[1,0]] + R(sin t) D R(-sin t), D = diag(-1, 1/2),
     R(th) = rotation by th. Exact: y(t) = R(sin t) exp(D t) w with w = (1, 1), so y(0) = w.
     M(t) and M(s) do not commute and M has nonzero derivatives
     of all orders, so for this linear problem all the conditions b w 1 (words w in A and C) enter.
  R  Riccati, scalar, nonlinear, nonautonomous: y' = y^2 + t, y(t) = Ai'(-t)/Ai(-t) (Ai = Airy function; Ai(-t) > 0 on
     [0, 2.3]).
  K  Kepler problem, nonlinear, autonomous, 4-dim: q'' = -q/|q|^3, eccentricity 1/2, perihelion at t = 0; exact solution
     from Kepler's equation E - e sin E = t (solved by Newton's method in mpmath).
Local test: one step of size h = 2^-1 .. 2^-12 from t0 = 0.3 (exact initial value); error = max norm at t0 + h.
Global test: N = 2, 4, ..., 1024 steps of size 1/N on [0, 1]; error at t = 1.
Fail fast: a stage value with max norm above 1e3 stops that step ("stage blowup"); nothing is retried.
Observed order = log2(E(h)/E(h/2)): about p+1 (local) and p (global) for a method of order exactly p, once the
h^(p+1) (local) term dominates.
"""
import sys, time, hashlib
from mpmath import mp, mpf, sin, cos, exp, log, sqrt, nstr, fdot, airyai

FILE, n, PREC, ROUND = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
PROBS = sys.argv[5].split(',')
mp.prec = PREC

def num(s):
    x = mpf(s)
    return mpf(nstr(x, ROUND, strip_zeros=False)) if ROUND else x

rows = [dict() for _ in range(n)]; b = [mpf(0)] * n; seen = set()
for l in open(FILE):
    w = l.split()
    if not w or w[0][0] == '#': continue
    if w[0] == 'a':
        i, j = int(w[1]) - 1, int(w[2]) - 1; assert 0 <= j < i < n and j not in rows[i]; rows[i][j] = num(w[3])
    else:
        assert w[0] == 'b'; k = int(w[1]) - 1; assert 0 <= k < n and k not in seen; seen.add(k); b[k] = num(w[2])
assert len(seen) == n
A = [(list(r.keys()), list(r.values())) for r in rows]
c = [mp.fsum(v) for _, v in A]

def rot(th, v):
    return [cos(th)*v[0] - sin(th)*v[1], sin(th)*v[0] + cos(th)*v[1]]

D = [mpf(-1), mpf(1)/2]
def make(prob):
    if prob == 'L':
        def exact(t):
            return rot(sin(t), [exp(D[0]*t), exp(D[1]*t)])
        def f(t, y):
            s = sin(t); z = rot(-s, y); z = [D[0]*z[0], D[1]*z[1]]; z = rot(s, z)
            ct = cos(t)
            return [z[0] - ct*y[1], z[1] + ct*y[0]]
        return exact, f, 2
    if prob == 'R':
        exact = lambda t: [airyai(-t, derivative=1)/airyai(-t)]
        f = lambda t, y: [y[0]**2 + t]
        return exact, f, 1
    if prob == 'K':
        e = mpf(1)/2; se = sqrt(1 - e*e)
        def exact(t):
            E = t
            for _ in range(200):
                d = (E - e*sin(E) - t)/(1 - e*cos(E)); E -= d
                if abs(d) < mpf(2)**(-PREC + 8): E -= (E - e*sin(E) - t)/(1 - e*cos(E)); break
            else: raise RuntimeError('Kepler equation: no convergence')
            r = 1 - e*cos(E)
            return [cos(E) - e, se*sin(E), -sin(E)/r, se*cos(E)/r]
        def f(t, y):
            r3 = (y[0]**2 + y[1]**2)**(mpf(3)/2)
            return [y[2], y[3], -y[0]/r3, -y[1]/r3]
        return exact, f, 4
    raise ValueError(prob)

class Blowup(Exception): pass

def step(f, t, y, h, d):
    K = []
    for i in range(n):
        J, a = A[i]
        Y = [y[q] + h*fdot(a, [K[j][q] for j in J]) if J else y[q] for q in range(d)]
        if max(abs(x) for x in Y) > 1000: raise Blowup(i + 1)
        K.append(f(t + c[i]*h, Y))
    return [y[q] + h*fdot(b, [k[q] for k in K]) for q in range(d)]

err = lambda y, z: max(abs(p - q) for p, q in zip(y, z))
print('file', FILE.split('/')[-1], 'md5', hashlib.md5(open(FILE, 'rb').read()).hexdigest(), 'stages', n, 'prec bits', PREC,
      'coefficients', ('rounded to %d digits' % ROUND) if ROUND else 'as stored')
print('c in [%s, %s], max|a| %s, max|b| %s, sum b - 1 = %s' % (nstr(min(c), 6), nstr(max(c), 6),
      nstr(max(abs(x) for _, v in A for x in v), 3), nstr(max(map(abs, b)), 3), nstr(mp.fsum(b) - 1, 3)), flush=True)
T0 = time.time()
for prob in PROBS:
    exact, f, d = make(prob)
    print('\nproblem %s, local error (one step from t0 = 0.3)' % prob); print('   h        error        log2 ratio')
    t0 = mpf(3)/10; prev = None
    for k in range(1, 13):
        h = mpf(2)**-k
        try: e = err(step(f, t0, exact(t0), h, d), exact(t0 + h))
        except Blowup as x:
            print('   2^-%-3d stage blowup (|Y| > 1e3) at stage %s' % (k, x), flush=True); prev = None; continue
        print('   2^-%-3d %12s  %s' % (k, nstr(e, 4), nstr(log(prev/e, 2), 5) if prev else ''), flush=True); prev = e
    print('problem %s, global error at t = 1 (N steps of 1/N from t = 0)' % prob); print('   N        error        log2 ratio')
    prev = None
    for N in (2, 4, 8, 16, 32, 64, 128, 256, 512, 1024):
        h = mpf(1)/N; y = exact(mpf(0))
        try:
            for s in range(N): y = step(f, s*h, y, h, d)
        except Blowup as x:
            print('   %-5d  stage blowup (|Y| > 1e3) at stage %s of step %d' % (N, x, s + 1), flush=True); prev = None; continue
        e = err(y, exact(mpf(1)))
        print('   %-5d  %12s  %s' % (N, nstr(e, 4), nstr(log(prev/e, 2), 5) if prev else ''), flush=True); prev = e
print('\ntime %.0f s' % (time.time() - T0))
