"""Sum the counters of ../logs/controls_<q>_<state>.txt into ../logs/summary.txt"""
import glob, os, re
from collections import Counter

here = os.path.dirname(os.path.abspath(__file__))
logs = os.path.join(here, '..', 'logs')
tot = Counter()
probs = []
files = sorted(glob.glob(os.path.join(logs, 'controls_*_*.txt')))
primes = set()
for fn in files:
    m = re.match(r'controls_(\d+)_(\w+)\.txt', os.path.basename(fn))
    if not m:
        continue
    primes.add(int(m.group(1)))
    txt = open(fn).read()
    if 'problems:' not in txt:
        probs.append('%s: incomplete run' % os.path.basename(fn))
    for line in txt.splitlines():
        mm = re.match(r'^\s+(\d+)  (.*)$', line)
        if mm:
            tot[mm.group(2)] += int(mm.group(1))
        elif line.startswith('   (') or line.startswith('Traceback') or 'Error' in line:
            probs.append('%s: %s' % (os.path.basename(fn), line.strip()))
        elif line.startswith('problems:') and line.strip() != 'problems: 0':
            probs.append('%s: %s' % (os.path.basename(fn), line.strip()))
out = ['files %d, primes %s' % (len(files), sorted(primes))]
out += ['%7d  %s' % (v, k) for k, v in sorted(tot.items())]
out += ['problem / info lines: %d' % len(probs)] + ['  ' + p for p in probs]
open(os.path.join(logs, 'summary.txt'), 'w').write('\n'.join(out) + '\n')
print('\n'.join(out))
