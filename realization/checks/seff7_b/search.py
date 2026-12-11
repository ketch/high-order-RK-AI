"""Random-start LM search for (s stages, effective order p) in the joint formulation of eob.py.

Usage: python3 search.py s p fam c2 nstarts seed outprefix [maxnfev] [initscale]
  fam: all (beta eliminated exactly, class Elim) | alljoint (joint A, b, beta) | L3 (leaves <= 3) |
       H3 (height <= 3) | L4 (leaves <= 4)   (families: joint formulation, class System)
  c2 : 'free' or a number (a_21 = c_2 fixed)
Log line per start: residual = max_t gamma(t) |(alpha*beta)(t) - (beta*e)(t)| at the LM end point (Float64),
plus the 2-norm, c_2, max |A, b|, max |beta|, nfev, LM status, time. Points with residual < 1e-10 go to
outprefix.sol (theta vector); the best point of the run goes to outprefix.best.
"""
import sys, os, time
import numpy as np
from scipy.optimize import least_squares
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import eob

FAMS = {'alljoint': None, 'L3': lambda t: eob.leaves(t) <= 3, 'H3': lambda t: eob.height(t) <= 3,
        'L4': lambda t: eob.leaves(t) <= 4}


def main():
    s, p = int(sys.argv[1]), int(sys.argv[2])
    fam = sys.argv[3]; c2 = sys.argv[4]
    nstarts, seed = int(sys.argv[5]), int(sys.argv[6]); pre = sys.argv[7]
    maxnfev = int(sys.argv[8]) if len(sys.argv) > 8 else 4000
    isc = float(sys.argv[9]) if len(sys.argv) > 9 else 1.0
    fix = {} if c2 == 'free' else {(2, 1): float(c2)}
    if fam == 'all':
        S = eob.Elim(s, p, fix=fix); S.nAb = S.n; S.nbeta = 0
    else:
        S = eob.System(s, p, fam=FAMS[fam], fix=fix)
    rng = np.random.default_rng(seed)
    log = open(pre + '.log', 'a'); solf = open(pre + '.sol', 'a')
    print('# joint LM s=%d p=%d fam=%s c2=%s m=%d n=%d nbeta=%d seed=%d maxnfev=%d initscale=%g'
          % (s, p, fam, c2, S.m, S.n, S.nbeta, seed, maxnfev, isc), file=log, flush=True)
    best = (np.inf, None)
    for k in range(1, nstarts + 1):
        th0 = np.zeros(S.n)
        th0[:S.nAb] = isc * rng.normal(size=S.nAb)
        t0 = time.time()
        try:
            sol = least_squares(S.resid, th0, jac=S.jac, method='lm', xtol=1e-15, ftol=1e-15, gtol=1e-15,
                                max_nfev=maxnfev, x_scale=os.environ.get('XSCALE', 'jac') if os.environ.get('XSCALE', 'jac') == 'jac' else float(os.environ['XSCALE']))
            th = sol.x; status = sol.status; nfev = sol.nfev
        except Exception as ex:  # report, do not hide
            print('start %d error %r' % (k, ex), file=log, flush=True)
            continue
        r = S.resid(th)
        rinf = np.abs(r).max() if np.all(np.isfinite(r)) else np.inf
        A, b = S.tableau(th)
        c = A.sum(axis=1)
        mAb = max(np.abs(A).max(), np.abs(b).max())
        if fam == 'all':
            S.eval(th, deriv=False); mbe = np.abs(S._beta).max()
        else:
            mbe = np.abs(th[S.nAb:]).max() if S.nbeta else 0.0
        gap = min(abs(c[i] - c[j]) for i in range(s) for j in range(i))
        print('start %d ok %d res %.3e res2 %.3e c2 %.4e maxAb %.3e maxbeta %.3e gap %.2e nfev %d status %d time %.1f'
              % (k, rinf < 1e-10, rinf, np.linalg.norm(r), c[1], mAb, mbe, gap, nfev, status, time.time() - t0),
              file=log, flush=True)
        if rinf < 1e-10:
            print('# start %d res %.3e' % (k, rinf), file=solf)
            print(' '.join(repr(float(v)) for v in th), file=solf, flush=True)
        if rinf < best[0]:
            best = (rinf, th.copy())
            with open(pre + '.best', 'w') as f:
                print('# start %d res %.3e (A strict lower row by row incl. fixed, then b, then beta)' % (k, rinf), file=f)
                print(' '.join(repr(float(v)) for v in list(A[np.tril_indices(s, -1)]) + list(b) +
                               (list(S._beta) if fam == 'all' else list(th[S.nAb:]))), file=f)
    log.close(); solf.close()


if __name__ == '__main__':
    main()
