"""Run hensel.lift on every one-end solution that passed the partner test in the fp_sweep logs given on the
command line, and on the first few solutions that failed it (controls: their remainder valuation must be 0)."""
import sys, re, ast
from hensel import lift

pat = re.compile(r"\[M\] one-end solution (\S+) (\S+) (\S+) (.*?) a b lambda c w (\d+) (\d+) (\d+) (\d+) (\d+) f_phys \[.*?\] (.*)$")
controls = 0
for name in sys.argv[1:]:
    p = int(re.search(r'_(\d+)\.log', name).group(1))
    for line in open(name):
        m = pat.match(line.strip())
        if not m:
            continue
        st, flag, kind = m.group(1), m.group(2), m.group(3)
        X = [int(m.group(i)) for i in range(5, 10)]
        why = m.group(10)
        if kind != 'ord':
            print('[M] skipped exceptional-chart solution', p, st, flag, X, why)
            continue
        if why == 'passes' or (why == 'division residual' and controls < 6):
            if why != 'passes':
                controls += 1
            r = lift(p, st, flag, X, 6)
            r.pop('valuations', None); r.pop('X', None)
            print('[M]', 'PASS' if why == 'passes' else 'control (%s)' % why, 'p=%d' % p, st, flag, X, r, flush=True)
