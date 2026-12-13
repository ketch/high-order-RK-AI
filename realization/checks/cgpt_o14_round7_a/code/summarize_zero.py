"""Deduplicate and classify the centers found by zero_search.py; print counts and the tau orders per class."""
import sys, json
from collections import defaultdict
recs = [json.loads(l) for f in sys.argv[1:] for l in open(f)]
cent = {}
for d in recs:
    k, X, D = (complex(d[v].replace(' ', '')) for v in ('k', 'X', 'D'))
    key = (d['system'], round(k.real, 12), round(k.imag, 12), round(X.real, 12), round(X.imag, 12), round(D.real, 12), round(D.imag, 12))
    if key in cent:
        continue
    cent[key] = d
CHART = ('k', 'k1', 'X', 'D', 'T', 'DmX', 'u', 'delta', 'opening', 'n6')
def cls(d):
    g = d['guards']; k = complex(d['k'].replace(' ', '')); X = complex(d['X'].replace(' ', ''))
    bad = [n for n in CHART if g[n] < 1e-30]
    if bad:
        return 'chart guard zero: ' + ','.join(bad)
    tags = []
    if g['n1'] < 1e-30: tags.append('n1=0')
    if g['n2'] < 1e-30: tags.append('n2=0')
    if g['s'] < 1e-30: tags.append('s=0')
    if g['DmT'] < 1e-30: tags.append('D=T')
    if g['TmX'] < 1e-30: tags.append('T=X')
    if abs(X - (1 - k)) < 1e-30: tags.append('X=1-k')
    return d['system'] + ' ' + (' '.join(tags) or 'generic')
by = defaultdict(list)
for d in cent.values():
    by[cls(d)].append(d)
for c, L in sorted(by.items()):
    orders = sorted(set(round(d['tau_order'], 2) for d in L if 'tau_order' in d))
    korders = sorted(set(round(d['k_order'], 2) for d in L if 'k_order' in d))
    ks = sorted(set(complex(d['k'].replace(' ', '')).real.__round__(6) for d in L))
    print(f'{c:40s} centers {len(L):4d}  tau orders {orders}  k-k* orders {korders}  follow errors {sum(1 for d in L if "follow_error" in d)}')
    if len(L) <= 12:
        print('      real parts of k:', ks)
