"""Power series in h of the local error of one step for the nonlinear problems R and K of ode33.py (checker B, explicit33).
Usage: python3 local_series.py FILE STAGES NMAX DPS
One step from t0 = 0.3 with the exact initial value; the stage values Y_i(h), the stage derivatives K_i(h) = f(t0 + c_i h, Y_i(h))
and the numerical solution y0 + h sum b_j K_j(h) are computed as truncated power series in h (degree NMAX), the exact solution
from the Taylor recursion of the ODE. Prints the coefficients e_k of h^k of the local error (max norm over components), k = 1..NMAX,
and the max norm of the summed series at h = 2^-m, to compare with the observed local errors of ode33.py.
R: y' = y^2 + t (scalar).  K: Kepler, q'' = -q/|q|^3, e = 1/2 (as in ode33.py).
Numerical [N]; the coefficients of the tableau are used as stored."""
import sys
from mpmath import mp, mpf, nstr, sin, cos, sqrt, airyai
FILE, n, NM, dps = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]); mp.dps = dps
Ad = [dict() for _ in range(n)]; b = [mpf(0)]*n
for l in open(FILE):
    w = l.split()
    if not w or w[0][0] == '#': continue
    if w[0] == 'a': Ad[int(w[1]) - 1][int(w[2]) - 1] = mpf(w[3])
    else: b[int(w[1]) - 1] = mpf(w[2])
c = [mp.fsum(r.values()) for r in Ad]; t0 = mpf(3)/10

def mul_k(a, b_, k):            # coefficient k of the product of series a, b_ (lists with at least k+1 terms)
    return mp.fsum(a[i]*b_[k - i] for i in range(k + 1))
def pow_k(g, f, alpha, k):      # coefficient k of g = f^alpha, given g[0..k-1], f[0..k]; g' f = alpha f' g
    if k == 0: return f[0]**alpha
    return mp.fsum(((alpha*(k - i) - i)*f[k - i]*g[i]) for i in range(k))/(k*f[0])

def run(prob):
    if prob == 'R':
        d = 1; y0 = [airyai(-t0, derivative=1)/airyai(-t0)]
        def fk(Y, st, ci, k):          # coefficient k of f(t0 + ci h, Y(h)); st: per-stage state (unused)
            return [mul_k(Y[0], Y[0], k) + (t0 if k == 0 else 0) + (ci if k == 1 else 0)]
    else:
        d = 4; e = mpf(1)/2; se = sqrt(1 - e*e); E = t0
        for _ in range(500):
            dE = (E - e*sin(E) - t0)/(1 - e*cos(E)); E -= dE
            if abs(dE) < mpf(10)**(-dps + 5): break
        r = 1 - e*cos(E); y0 = [cos(E) - e, se*sin(E), -sin(E)/r, se*cos(E)/r]
        def fk(Y, st, ci, k):
            st.setdefault('r2', []).append(mul_k(Y[0], Y[0], k) + mul_k(Y[1], Y[1], k))
            st.setdefault('g', []).append(pow_k(st['g'], st['r2'], mpf(-3)/2, k))
            return [Y[2][k], Y[3][k], -mul_k(Y[0], st['g'], k), -mul_k(Y[1], st['g'], k)]
    # numerical step
    Y = [[[] for _ in range(d)] for _ in range(n)]; Kc = [[[] for _ in range(d)] for _ in range(n)]; S = [dict() for _ in range(n)]
    num = [[y0[q]] for q in range(d)]
    for k in range(NM + 1):
        for i in range(n):
            for q in range(d):
                Y[i][q].append(y0[q] if k == 0 else mp.fsum(a*Kc[j][q][k - 1] for j, a in Ad[i].items()))
            v = fk(Y[i], S[i], c[i], k)
            for q in range(d): Kc[i][q].append(v[q])
        if k < NM:
            for q in range(d): num[q].append(mp.fsum(b[j]*Kc[j][q][k] for j in range(n)))
    # exact Taylor series: y[k+1] = f-coefficient k / (k+1)
    ex = [[y0[q]] for q in range(d)]; st = {}
    for k in range(NM):
        v = fk(ex, st, mpf(1), k)
        for q in range(d): ex[q].append(v[q]/(k + 1))
    ek = [max(abs(num[q][k] - ex[q][k]) for q in range(d)) for k in range(NM + 1)]
    size = [max(abs(ex[q][k]) for q in range(d)) for k in range(NM + 1)]
    print('problem %s: coefficients e_k of h^k in the local error (max over components); |exact coefficient| in brackets' % prob)
    for k in range(1, NM + 1): print('   k = %2d  e_k = %-10s [%s]' % (k, nstr(ek[k], 3), nstr(size[k], 3)))
    hs = lambda m: max(abs(mp.fsum((num[q][k] - ex[q][k])*mpf(2)**(-m*k) for k in range(NM + 1))) for q in range(d))
    print('   max norm of the sum of the series (k <= %d) at h = 2^-m:' % NM, ' '.join('m=%d: %s' % (m, nstr(hs(m), 3)) for m in range(4, 13)))
    return ek
print('file', FILE.split('/')[-1], 'NMAX', NM, 'dps', dps)
for P in ('R', 'K'): run(P)
