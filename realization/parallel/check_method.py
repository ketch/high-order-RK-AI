"""Check a method file ('a i j value' / 'b i value', '#' header naming the stages and the order):
runs both order testers of realization/checks/tools (series_test_own.py: power series on three nonlinear
systems; forest_random.py: random elements of the forest spaces, all rooted trees) at order p+1, and
recomputes the levels of the dependency graph (an entry is a dependency iff it is listed and nonzero).
Usage: python3 check_method.py FILE [FILE ...]
Pass: every defect through order p below 1e-50 in both testers, and the defect at order p+1 above 1e-8 in
both (order exactly p); the levels give depth p. Prints one summary line per file; exit status 1 on any failure."""
import re, subprocess, sys, os
from fractions import Fraction
TOOLS = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'checks', 'tools')
bad = 0
for f in sys.argv[1:]:
    head = ''.join(l for l in open(f) if l.startswith('#'))
    s = int(re.search(r'(\d+) stages', head).group(1)); p = int(re.search(r'classical order (\d+)', head).group(1))
    dep = {i: set() for i in range(1, s + 1)}; nb = 0
    for l in open(f):
        w = l.split()
        if not w or w[0].startswith('#'): continue
        if w[0] == 'a' and Fraction(w[3]) != 0: dep[int(w[1])].add(int(w[2]))
        if w[0] == 'b': nb += 1
    assert nb == s
    lev = {}
    for i in range(1, s + 1):
        assert all(j < i for j in dep[i])
        lev[i] = max((lev[j] + 1 for j in dep[i]), default=0)
    depth = max(lev.values()) + 1
    sizes = [sum(1 for v in lev.values() if v == L) for L in range(depth)]
    o1 = subprocess.run([sys.executable, os.path.join(TOOLS, 'series_test_own.py'), f, str(s), str(p)],
                        capture_output=True, text=True, check=True).stdout
    o2 = subprocess.run([sys.executable, os.path.join(TOOLS, 'forest_random.py'), f, str(s), str(p), '1', '100'],
                        capture_output=True, text=True, check=True).stdout
    d1 = [[float(x) for x in l.split(':')[1].split()] for l in o1.splitlines() if l.startswith('system')]
    d2 = [float(x) for x in o2.split(':')[1].split()]
    through = max(max(max(d[:p]) for d in d1), max(d2[:p]))
    nxt1 = min(d[p] for d in d1); nxt2 = d2[p]
    ok = through < 1e-50 and nxt1 > 1e-8 and nxt2 > 1e-8 and depth == p
    bad += not ok
    print(f"{os.path.basename(f)}: s={s} p={p} depth={depth} level sizes={sizes} | max defect through order {p}: "
          f"{through:.1e} | order {p+1}: series min over systems {nxt1:.1e}, forest {nxt2:.1e} | {'PASS' if ok else 'FAIL'}")
sys.exit(1 if bad else 0)
