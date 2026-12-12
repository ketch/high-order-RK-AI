"""Random-start Levenberg-Marquardt (MINPACK via scipy) search for DIRK methods of order p with s stages.

usage: python3 search.py p s MODE nstarts seed tlimit outprefix [init [options]]
  MODE = 0        : a_11 = 0 fixed (positive control; first row literally zero)
       = <float>  : a_11 fixed at this nonzero value
       = free     : a_11 free, with a penalty residual mu/(1+(a11/delta)^2) that is large near a_11 = 0;
                    a converged point is then re-solved with a_11 fixed at its value (no penalty).
  init = n (default): A_ij ~ N(0, 0.4), b ~ N(1/s, 0.4)
       = c        : nodes c uniform in [-0.2, 1.2], random rows rescaled to the nodes, diag ~ U(0, 0.5)
Prints one line per success and a summary; successes are appended to outprefix.sol (one x per line).
"""
import sys, time
import numpy as np
from scipy.optimize import least_squares
from dirk_eval import DirkEval

p, s, MODE, nstart, seed, tlim, outp = (int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], int(sys.argv[4]),
                                        int(sys.argv[5]), float(sys.argv[6]), sys.argv[7])
INIT = sys.argv[8] if len(sys.argv) > 8 else 'n'
E = DirkEval(s, p)
i11 = E.aidx(0, 0)
FREE = MODE == 'free'
a11fix = None if FREE else float(MODE)
mu, delta = 1e-3, 0.05
TOL = 1e-11


OPTS = sys.argv[9].split(',') if len(sys.argv) > 9 and sys.argv[9] not in ('', '-') else []
# options: b<i>=<v> (weight fixed), a<i>.<j>=<v> (entry fixed; 's' allowed for i, j),
#          c<k>=<v> (node fixed via a_kk = v - sum_{m<k} a_km); <v> a float or a fraction like 1/16,
#          orig=<k>.<l> or orig=<k>.<j>.<l> : row l = alpha*row k (+ beta*row j), with c_k = c_j = 0
#          (a non-literal origin row u = e_l - alpha e_k (- beta e_j) with uA = 0, uC = 0).
from fractions import Fraction
FIXZ = {}      # index of x -> fixed value
CZERO = {}     # stage k (0-based) -> fixed node value
ORIG = []      # (l, [k, ...]) 0-based
for o in OPTS:
    o = o.replace('s', str(s)) if not o.startswith('orig') else o
    if o.startswith('orig='):
        st_ = [int(v) - 1 for v in o[5:].split('.')]
        ORIG.append((st_[-1], st_[:-1]))
        for k in st_[:-1]:
            CZERO[k] = 0.0
    else:
        key, val = o.split('=')
        val = float(Fraction(val))
        if key[0] == 'b':
            FIXZ[E.nA + int(key[1:]) - 1] = val
        elif key[0] == 'a':
            i, j = [int(v) - 1 for v in key[1:].split('.')]; FIXZ[E.aidx(i, j)] = val
        elif key[0] == 'c':
            CZERO[int(key[1:]) - 1] = val
        else:
            raise SystemExit('bad option ' + o)


class Param:
    """x(z) with exact dx/dz for the constraints above; a_11 fixed (value) or free."""
    def __init__(self, a11):
        det = set(FIXZ)
        if a11 is not None:
            det.add(i11)
        for k in CZERO:
            det.add(E.aidx(k, k))
        for (l, K) in ORIG:
            for m in range(l + 1):
                det.add(E.aidx(l, m))
        self.a11 = a11
        self.free = [m for m in range(E.nx) if m not in det]
        self.nal = sum(len(K) for (_, K) in ORIG)
        self.nz = len(self.free) + self.nal

    def x(self, z):
        nz = self.nz
        val = np.zeros(E.nx); grad = np.zeros((E.nx, nz))
        for q, m in enumerate(self.free):
            val[m] = z[q]; grad[m, q] = 1.0
        if self.a11 is not None:
            val[i11] = self.a11
        for m_, v_ in FIXZ.items():
            val[m_] = v_
        for k, ck in CZERO.items():
            kk = E.aidx(k, k)
            val[kk] = ck
            for m in range(k):
                val[kk] -= val[E.aidx(k, m)]; grad[kk] -= grad[E.aidx(k, m)]
        q0 = len(self.free)
        for (l, K) in ORIG:
            for m in range(l + 1):
                lm = E.aidx(l, m)
                for t, k in enumerate(K):
                    if m <= k:
                        km = E.aidx(k, m)
                        val[lm] += z[q0 + t] * val[km]
                        grad[lm] += z[q0 + t] * grad[km]; grad[lm, q0 + t] += val[km]
            q0 += len(K)
        return val, grad

    def z_from_x(self, x, rng):
        al = LAST_ALPHA if (LAST_ALPHA is not None and len(LAST_ALPHA) == self.nal) else rng.uniform(-1.5, 1.5, self.nal)
        z = np.concatenate([x[self.free], al])
        return z


LAST_ALPHA = None


def solve(x0, a11=None, penalty=False, maxfev=3000, rng=None):
    par = Param(a11)
    def fun(z):
        x, dxdz = par.x(z)
        r, J = E(x)
        J = J @ dxdz
        if penalty:
            a = x[i11]
            pr = mu / (1 + (a / delta) ** 2)
            dpr = -mu * 2 * a / delta ** 2 / (1 + (a / delta) ** 2) ** 2
            r = np.append(r, pr)
            J = np.vstack([J, dpr * dxdz[i11]])
        fun.J = J
        return r

    def jac(z):
        return fun.J

    z0 = par.z_from_x(x0, rng if rng is not None else np.random.default_rng(0))
    sol = least_squares(fun, z0, jac=jac, method='lm', xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=maxfev)
    x, _ = par.x(sol.x)
    global LAST_ALPHA
    LAST_ALPHA = sol.x[len(par.free):].copy()
    r = E(x, False)
    return x, np.linalg.norm(r), sol.nfev


def init(rng):
    if INIT == 'n':
        x = rng.normal(scale=0.4, size=E.nx)
        x[E.nA:] += 1.0 / s
    else:
        c = np.sort(rng.uniform(-0.2, 1.2, s))
        A = np.tril(rng.normal(size=(s, s)))
        for i in range(s):
            A[i, i] = rng.uniform(0, 0.5)
            off = A[i, :i].sum()
            if i > 0 and abs(off) > 1e-3:
                A[i, :i] *= (c[i] - A[i, i]) / off
        b = rng.normal(1.0 / s, 0.4, s)
        x = E.pack(A, b)
    return x


def describe(x):
    A, b = E.unpack(x)
    c = A.sum(1)
    zr = [i + 1 for i in range(s) if np.abs(A[i]).max() < 1e-8]
    return 'a11=%.6g c_s=%.6g a_ss=%.3g zero_rows=%s min|b|=%.2g' % (A[0, 0], c[-1], A[-1, -1], zr, np.abs(b).min())


rng = np.random.default_rng(seed)
t0 = time.time(); nsucc = 0; best = np.inf; st = -1; nfev_tot = 0
with open(outp + '.sol', 'a') as fo:
    for st in range(nstart):
        if time.time() - t0 > tlim:
            st -= 1
            break
        x0 = init(rng)
        LAST_ALPHA = None
        if FREE:
            x0[i11] = rng.choice([-1, 1]) * rng.uniform(0.1, 0.6)
            x, res, nf = solve(x0, penalty=True, rng=rng)
            nfev_tot += nf
            # re-solve with a_11 fixed at the value found (unless it went to 0)
            if abs(x[i11]) > 1e-6:
                x, res, nf = solve(x, a11=x[i11], rng=rng); nfev_tot += nf
        else:
            x, res, nf = solve(x0, a11=a11fix, rng=rng); nfev_tot += nf
        best = min(best, res)
        if res < TOL and np.abs(x).max() < 1e3:
            nsucc += 1
            print('start %d res %.2e %s' % (st, res, describe(x)), flush=True)
            fo.write('# p=%d s=%d mode=%s seed=%d start=%d res=%.3e\n' % (p, s, MODE, seed, st, res))
            fo.write(' '.join('%.17g' % v for v in x) + '\n')
            if ORIG:
                fo.write('# alpha ' + ' '.join('%.17g' % v for v in LAST_ALPHA) + '\n')
print('SUMMARY p=%d s=%d mode=%s init=%s opts=%s seed=%d: %d/%d successes (res<%.0e), best res %.2e, %.1f s, %d fev' %
      (p, s, MODE, INIT, ','.join(OPTS) or '-', seed, nsucc, st + 1, TOL, best, time.time() - t0, nfev_tot), flush=True)
