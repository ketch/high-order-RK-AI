"""Aggregate the fp_sweep logs: per state/flag, number of primes, one-end solutions and partner outcomes."""
import sys, re, ast
tot = {}
primes = set()
passes = []
for name in sys.argv[1:]:
    for line in open(name):
        m = re.match(r"\[M\] p=(\d+) (\S+) (\S+) one-end counts (\{.*?\}) partner outcomes (\{.*\})", line)
        if m:
            p = int(m.group(1)); primes.add(p)
            key = (m.group(2), m.group(3))
            cnt = ast.literal_eval(m.group(4)); out = ast.literal_eval(m.group(5))
            d = tot.setdefault(key, {'primes': 0, 'shapes': 0, 'scale': 0, 'onesided': 0, 'outcomes': {}})
            d['primes'] += 1
            for k in ('shapes', 'scale', 'onesided'):
                d[k] += cnt[k]
            for k, v in out.items():
                d['outcomes'][k] = d['outcomes'].get(k, 0) + v
        if 'passes the partner test' in line:
            passes.append(line.strip())
print('primes:', len(primes), min(primes), '..', max(primes))
print('%-4s %-3s %6s %8s %8s %8s  %s' % ('st', 'fl', 'primes', 'shapes', 'scale', 'one-end', 'partner outcomes'))
for key in sorted(tot):
    d = tot[key]
    print('%-4s %-3s %6d %8d %8d %8d  %s' % (key[0], key[1], d['primes'], d['shapes'], d['scale'], d['onesided'], d['outcomes']))
for x in passes:
    print(x)
