"""summ_downs.py: summary of downs.py logs.  usage: python3 summ_downs.py LOG ..."""
import sys, json, collections
cnt = collections.Counter(); viol = collections.Counter(); ex = {}
nsp = collections.Counter()
for fn in sys.argv[1:]:
    for line in open(fn):
        if not line.startswith('{'): continue
        r = json.loads(line); nsp[(r['b'], r['x'])] += 1
        for s in r['seqs']:
            if s['n'] == r['x']: cnt[('nodown', r['b'], r['x'], s['n'])] += 1; continue
            key = (r['b'], r['x'], s['n'], s['xp'], s['b2'], s['lam'], s['r'], s['delta'], s['dPK'])
            cnt[key] += 1
            for c in ('claimD', 'lamD', 'fnext_in_P'):
                if not s[c]: viol[c] += 1
            if s['dPK'] != r['b'] - s['b2']: viol['dPK'] += 1
            if s['mono_n']: viol['mono_n'] += 1
            ex.setdefault(key, (fn, r['desc'], r['k']))
print('killable spaces (b, x):', sorted(nsp.items()))
print('key = (b, x, n, xp, b2, lam, r, delta, dPK): count')
for k, v in sorted(cnt.items(), key=str): print(k, v)
print('violations:', dict(viol))
