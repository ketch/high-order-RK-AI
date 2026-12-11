"""Gamma-scaled residuals |gamma b.Phi - 1| (rho <= p) and |(rho+1) gamma bbar.Phi - 1| (rho <= p-1), max."""
import os, sys
import mpmath as mp
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import rknchk as R
mp.mp.dps = 150
MD = os.path.abspath(os.path.join(HERE, '..', '..', 'rkn', 'order10', 'methods'))
for fn in sorted(os.listdir(MD)):
    if not (fn.startswith('s10_p10') or fn.startswith('s9_p9')):
        continue
    p = 10 if fn.startswith('s10') else 9
    M = R.read_method(os.path.join(MD, fn))
    r = R.residuals(M, p)
    g = max(r[n][2] for n in range(1, p))                                    # orders < p, both kinds
    gp = max(r[p][0] * R.gamma(t) for t in R.trees(p))                       # upper bound, order p, b only
    print(f'{fn}: gamma-scaled max, orders < {p}: {mp.nstr(g, 3)}; order {p} (bound): {mp.nstr(gp, 3)}')
