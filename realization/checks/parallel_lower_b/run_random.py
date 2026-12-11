"""More random schedules for the tests of run_checks.py.  Usage: python3 run_random.py P NSCHED EXTRA SEED
(P = order of midpoint extrapolation, NSCHED random schedules in D = P + e steps for e in 0..EXTRA)."""
import sys, random
from run_checks import *

p, nsched, extra, seed = map(int, sys.argv[1:5])
rng = random.Random(seed)
seq = list(range(2, p + 1, 2))
A, b, stages = gragg(seq)
dep = deps(A, F)
log = []
tot = {}
for e in range(extra + 1):
    for t in range(nsched):
        g = random_schedule(dep, p + e, rng)
        _, nv = check_all(f"midpoint p={p} D={p+e} random {t}", A, b, g, p, p + e, log, rowtest=(t < 3))
        for kk, v in nv.items():
            tot[kk] = tot.get(kk, 0) + v
import re
tests = {}
for line in log:
    m = re.findall(r'(\w+) (\d+)/(\d+)', line) if 'tests/violations' in line else []
    for kk, a, v in m:
        tests[kk] = tests.get(kk, 0) + int(a)
print("\n".join(l for l in log if 'VIOL' in l or 'fails' in l))
print("tests:", tests)
print("violations:", tot)
import run_checks, collections
print("Cor 3a: histogram of (first new-pivot step) - (2k+2-g):", sorted(collections.Counter(run_checks.SLACK).items(), key=lambda x: (x[0] is None, x[0])))
