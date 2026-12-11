"""summarize.py: tables from the survey logs (logs/s_FAMILY_P.log).  usage: python3 -B summarize.py LOG ..."""
import sys, json, os
from collections import Counter
tot = Counter()
for fn in sys.argv[1:]:
    recs = [json.loads(l) for l in open(fn) if l.startswith('{')]
    c = Counter()
    for r in recs:
        b, x = r['b'], r['x']; nm = not r['mono']
        c['spaces'] += 1; c['b=%d' % min(b, 6)] += 1
        c['monomial'] += r['mono']
        for v in r['viol']: c['VIOLATION ' + v] += 1
        if nm: c['L2i tested'] += 1
        if r['mono'] and r['maxL'] >= b: c['neg L2i: monomial, some dim L_c >= b'] += 1
        if r['L9hyp']: c['L9 hyp holds'] += 1; c['L9 hyp holds, f exists'] += r['f_exists']
        else: c['L9 hyp fails'] += 1; c['neg L9: hyp fails, f exists'] += r['f_exists']
        if nm and r['dimL0'] == b - 1 and x >= 2: c['L2ii tested'] += 1
        if nm and r['dimL0'] < b - 1 and r['f_exists']: c['neg L2ii: dim L0 < b-1, f exists'] += 1
        c['(H) holds'] += r['H']
        if r['H']: c['(H) and S_3 = S_2 and not killable'] += (len(r['levels']) <= 2 and not r['killable'])
        else: c['(H) fails'] += 1; c['(H) fails, level 3 occurs'] += len(r['levels']) > 2
        c['Prop1(i) agree'] += r['H'] == r['S2K_in_H']
        if nm and x >= 2 * b - 1 and b <= 4: c['x>=2b-1, b<=4, no mono'] += 1; c['x>=2b-1, b<=4: level 3 occurs'] += len(r['levels']) > 2
        if r['killable']:
            c['killable'] += 1; c['killable (b=%d, x=%d)' % (b, x)] += 1
            c['kill sequences'] += len(r.get('kill_seqs', []))
            c['kills with down stage before W killed'] += len(r.get('downs', []))
            if x > 2 * b - 2: c['KILLABLE with x > 2b-2'] += 1
        else:
            if r.get('partial_block', 0) >= 2 * b - 1: c['neg T10: not killable, independent block >= 2b-1'] += 1
        if r.get('relaxed_killable') and x > b * (b - 1): c['neg (c): relaxed model kills with x > b(b-1)'] += 1
    print('==', os.path.basename(fn))
    for k in sorted(c): print('   %-55s %d' % (k, c[k]))
    tot.update(c)
print('== total')
for k in sorted(tot): print('   %-55s %d' % (k, tot[k]))
