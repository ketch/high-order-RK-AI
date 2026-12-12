"""Power of the (7, 7) runs of this check against the matched (8, 7) controls of this check.
usage: python3 power.py   (numbers typed from logs/summary.txt; genuine counts after both refinements)
For each run: control rate g/n with its 95% Clopper-Pearson interval, expected (7, 7) genuine N * g/n,
P(0 successes) = exp(-expected), q95 = 1 - 0.05^(1/N), excluded factor = (lower CP end) / q95."""
import sys
from scipy.stats import beta
import math
G = {k: int(v) for k, v in (a.split('=') for a in sys.argv[1:])}
runs = [  # (7, 7) run, starts, control, control starts, control genuine (default: first refinement)
    ('S23d', 2576, 'C23d', 1241, 32), ('S23f', 2053, 'C23f', 1218, 17),
    ('S34d', 2593, 'C34d', 1243, 6), ('S34f', 2064, 'C34f', 1212, 7),
    ('S45d', 2624, 'C45d', 1212, 2), ('S45f', 2069, 'C45f', 1206, 1),
    ('S47f', 2057, 'C48f', 1195, 2), ('S27f', 2064, 'C28f', 1215, 4)]
print('%-5s %6s  %-5s %9s %7s %17s %9s %8s %8s %7s' % ('run', 'starts', 'ctl', 'genuine', 'rate', '95% CI', 'expected',
      'P(0)', 'q95', 'factor'))
for r, N, c, n, g in runs:
    g = G.get(c, g)
    lo = beta.ppf(0.025, g, n - g + 1) if g > 0 else 0.0
    hi = beta.ppf(0.975, g + 1, n - g)
    q95 = 1 - 0.05 ** (1 / N)
    ex = N * g / n
    print('%-5s %6d  %-5s %4d/%4d %6.2f%% %7.3f%%-%6.3f%% %9.1f %8.1e %8.1e %7.1f' % (r, N, c, g, n, 100 * g / n, 100 * lo,
          100 * hi, ex, math.exp(-ex), q95, lo / q95))
