"""Section 5. Stage i applies M(x_i h) + beta_i h M'(x_i h) (one product per stage; not the same as two merged stages), or a two-node average
(1-w_i) M(x_i h) + w_i M(z_i h).  Least squares on all 2^p-1 conditions, complex-step-free analytic chain rule through functional_model.
 python3 confluent_model.py der|two p s nstarts seed"""
import sys, time, numpy as np
from scipy.optimize import least_squares
from functional_model import make
kind, p, s, N, seed = sys.argv[1], *map(int, sys.argv[2:6])
f, n0 = make(p, s, False); na = s*(s-1)//2; K = np.arange(p); q = 2 if kind == 'der' else 3
pw = lambda x, k: np.where(k >= 0, x[:, None]**np.maximum(k, 0), 0.0)
def lam(z):
    z = z.reshape(q, s); x = z[0]; D = np.zeros((s, p, q*s)); I = np.arange(s)
    if kind == 'der':
        b = z[1]; L = pw(x, K)+b[:, None]*K*pw(x, K-1)
        D[I, :, I] = K*pw(x, K-1)+b[:, None]*K*(K-1)*pw(x, K-2); D[I, :, s+I] = K*pw(x, K-1)
    else:
        w, y = z[1][:, None], z[2]; L = (1-w)*pw(x, K)+w*pw(y, K)
        D[I, :, I] = (1-w)*K*pw(x, K-1); D[I, :, s+I] = pw(y, K)-pw(x, K); D[I, :, 2*s+I] = w*K*pw(y, K-1)
    return L.ravel(), D.reshape(s*p, q*s)
def g(x):
    L, D = lam(x[na+s:]); r, J = f(np.r_[x[:na+s], L]); return r, np.c_[J[:, :na+s], J[:, na+s:]@D]
rng = np.random.default_rng(seed); n = na+s+q*s
x = rng.normal(size=n); d = rng.normal(size=n); e = 1e-6
assert np.allclose((g(x+e*d)[0]-g(x-e*d)[0])/2/e, g(x)[1]@d, rtol=1e-5, atol=1e-3)
res = []; t = time.time()
for _ in range(N):
    x0 = np.r_[rng.normal(size=na+s)*.6, rng.uniform(0, 1, s), rng.normal(size=s)*.3]
    if q == 3: x0 = np.r_[x0, rng.uniform(0, 1, s)]
    o = least_squares(lambda x: g(x)[0], x0, jac=lambda x: g(x)[1], max_nfev=400, xtol=1e-15, ftol=1e-15, gtol=1e-15)
    res.append((np.abs(o.fun).max(), np.abs(o.x).max(), o.x))
    if time.time()-t > 50: break
res.sort(key=lambda a: a[0])
print(f'{kind} p={p} s={s} unknowns {n}: starts {len(res)}, solved {sum(a[0]<1e-11 for a in res)}; best', ['%.1e, %.1e' % a[:2] for a in res[:3]])
if res[0][0] < 1e-11: np.set_printoptions(precision=4, suppress=True); print(res[0][2][na+s:].reshape(q, s))
