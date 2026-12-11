"""Lemmas 1-3, Corollary 3a and Lemma 2 on the stored parallel methods (realization/parallel/methods/), numerically:
mpmath at 90 digits, rank decisions with an absolute tolerance TOL (run with two tolerances to see that the ranks do
not depend on it).  Usage: python3 stored.py TOL NRANDOM"""
import sys, re, glob, random, os
import mpmath
import run_checks
from run_checks import check_all
from plow import *

tol = mpmath.mpf(sys.argv[1]); nrand = int(sys.argv[2])
mpmath.mp.dps = 90
Fn = Field(exact=False, tol=tol)
run_checks.F = Fn   # check_all uses the module-level field
import plow
rng = random.Random(7)
tot = {}
for path in sorted(glob.glob('../../parallel/methods/*.txt')):
    name = os.path.basename(path)
    m = re.match(r's(\d+)_p(\d+)(lin)?_d(\d+)', name)
    s, p, D = int(m.group(1)), int(m.group(2)), int(m.group(4))
    A, b = read_method(path)
    dep = deps(A, Fn, thresh=mpmath.mpf('1e-60'))
    lev = levels(dep)
    assert max(lev) + 1 == D, (name, max(lev) + 1, D)
    # deps() of check_all uses Fn.iszero with tol; make sure it gives the same graph
    assert deps(A, Fn) == dep, name
    log = []
    scheds = [('levels', lev)] + [(f'random{t}', random_schedule(dep, D, rng)) for t in range(nrand)]
    for lab, g in scheds:
        try:
            _, nv = check_all(f"{name} {lab}", A, b, g, p, D, log)
        except AssertionError as e:
            log.append(f"{name} {lab}: ASSERTION {e}")
            continue
        for kk, v in nv.items():
            tot[kk] = tot.get(kk, 0) + v
    print("\n".join(log), flush=True)
print("TOTAL violations:", tot)
