"""Checker A (seff7_search): power of the (7,7) searches against matched (8,7) controls (same eo7.jl settings and start
distribution; only s differs). Counts are from recount.txt (starts) and classify_a_real.txt / classify of the
complex controls (genuine). Clopper-Pearson 95% intervals; for 0 successes in N starts the one-sided 95% upper bound
of the per-start rate is 1 - 0.05^(1/N) (about 3/N).
"Excluded factor" = (lower 95% bound of the control rate) / (upper 95% bound of the (7,7) rate): a (7,7) per-start
success rate smaller than the control's by more than this factor is compatible with the data.
Usage: python3 power.py"""
from scipy.stats import beta

def cp(k, n, a=0.05):
    lo = 0.0 if k == 0 else beta.ppf(a / 2, k, n - k + 1)
    hi = 1.0 if k == n else beta.ppf(1 - a / 2, k + 1, n - k)
    return lo, hi

# setting: ((7,7) runs, starts), (control runs, genuine, starts)
rows = [
    ('real d1, delta 1e-3, R 100, unif nodes, isc 0.5', 'A1-A4', 58818, 'K12+K6', 56 + 19, 3048 + 778),
    ('real d1, delta 1e-3, R 100, normal isc 1', 'D1', 14463, 'K13', 30, 1584),
    ('real d1, delta 1e-3, R 100, normal isc 0.5', 'M1', 1374, 'K4', 10, 777),
    ('real d1, delta 3e-3, R 300, unif, isc 1', 'E1', 14431, 'K14', 10, 1563),
    ('real d1, delta 1e-2, R 100, unif, isc 0.5', 'B1+M3', 14738 + 1405, '(none matched; K5 has normal starts)', None, None),
    ('real d1, no barrier, normal isc 0.5', 'M4', 1388, 'K3', 15, 822),
    ('real full, delta 1e-3, R 100, unif, isc 0.5', 'C1', 12739, 'K15+K7', 16 + 5, 1447 + 705),
    ('real full, delta 1e-3, R 100, normal isc 0.5', 'M2', 1156, 'K2', 8, 693),
    ('complex d1, delta 1e-3, R 100, normal isc 0.5', 'X1_1..8', 16646, 'K10', 14, 188),
]
import sys
extra = {}
for a in sys.argv[1:]:          # e.g. K16=g/n K17=g/n
    k, v = a.split('='); g, n = v.split('/'); extra[k] = (int(g), int(n))
if 'K16' in extra:
    rows.append(('complex full, delta 1e-3, R 100, normal isc 0.5', 'X2_6, X2_7', 4054, 'K16', *extra['K16']))
if 'K17' in extra:
    rows.append(('complex d1, delta 1e-3, R 100, unif, isc 0.5', 'X3_1, X3_2', 3976, 'K17', *extra['K17']))

print('| setting | (7,7) runs | (7,7) starts | 95% upper bound of (7,7) rate | control | genuine / starts | control rate (95% CI) | expected genuine at control rate (95% CI) | excluded factor |')
print('|---|---|---|---|---|---|---|---|---|')
for name, r77, n77, ctl, g, n in rows:
    up = 1 - 0.05 ** (1 / n77)
    if g is None:
        print('| %s | %s | %d | %.1e | %s | - | - | - | - |' % (name, r77, n77, up, ctl))
        continue
    lo, hi = cp(g, n)
    print('| %s | %s | %d | %.1e | %s | %d / %d | %.2f%% (%.2f-%.2f%%) | %.0f (%.0f-%.0f) | %.0f |' % (
        name, r77, n77, up, ctl, g, n, 100 * g / n, 100 * lo, 100 * hi, n77 * g / n, n77 * lo, n77 * hi, lo / up))
