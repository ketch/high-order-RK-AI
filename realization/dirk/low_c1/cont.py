"""Continuation in a_11 from methods with a_11 = 0 (zero first row) to a_11 != 0.

usage: python3 cont.py p s in.sol out.sol tlimit "v1,v2,..." [fix]
  For each solution in in.sol (a_11 = 0), solve with a_11 = v1, then v2, ... (each from the previous point) by
  MINPACK LM.  fix: comma list of entries held at 0 during the continuation: 'b1', 'ass' (a_ss), e.g. "b1,ass".
  Prints the residual reached at each value; points with residual < 1e-11 at the last value go to out.sol.
"""
import sys, time
import numpy as np
from scipy.optimize import least_squares
from dirk_eval import DirkEval

p, s, fin, fout, tlim = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], sys.argv[4], float(sys.argv[5])
vals = [float(v) for v in sys.argv[6].split(',')]
fix = sys.argv[7].split(',') if len(sys.argv) > 7 else []
E = DirkEval(s, p)
held = {E.aidx(0, 0)}
if 'b1' in fix:
    held.add(E.nA)
if 'ass' in fix:
    held.add(E.aidx(s - 1, s - 1))
free = np.array([m for m in range(E.nx) if m not in held])


def solve(x):
    x = x.copy()

    def fun(z):
        x[free] = z
        r, J = E(x)
        fun.J = J[:, free]
        return r
    sol = least_squares(fun, x[free], jac=lambda z: fun.J, method='lm', xtol=1e-15, ftol=1e-15, gtol=1e-15,
                        max_nfev=3000)
    x[free] = sol.x
    return x, np.linalg.norm(E(x, False))


t0 = time.time(); n = 0; ok = 0
with open(fout, 'a') as fo:
    for l in open(fin):
        if l.startswith('#'):
            continue
        if time.time() - t0 > tlim:
            break
        x = np.array(list(map(float, l.split())))
        for m in held:
            x[m] = 0.0
        out = []
        for v in vals:
            x[E.aidx(0, 0)] = v
            x, res = solve(x)
            out.append('%.2g:%.1e' % (v, res))
        n += 1
        A, b = E.unpack(x)
        print('start', n, ' '.join(out), 'c_s=%.6f a_ss=%.2e b1=%.1e max|x|=%.1f' % (A.sum(1)[-1], A[-1, -1], b[0],
              np.abs(x).max()), flush=True)
        if res < 1e-11 and np.abs(x).max() < 1e3:
            ok += 1
            fo.write('# cont from %s, a11 path %s, res %.3e\n' % (fin.split('/')[-1], sys.argv[6], res))
            fo.write(' '.join('%.17g' % v for v in x) + '\n')
print('SUMMARY cont p=%d s=%d: %d/%d paths reached a11=%g with res<1e-11, %.1f s' % (p, s, ok, n, vals[-1], time.time() - t0))
