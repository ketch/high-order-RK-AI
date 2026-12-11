"""Checker A: build the eliminated system of lower7/gen_elim.py over Q for 8 stages and effective order 7
(its GF(P) domain replaced by QQ) and substitute the stored (8-stage, effective order 7) methods.
Usage: python3 qq_s8p7.py L7DIR METHODFILE..."""
import sys, os, time
import mpmath as mp
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(1, sys.argv[1])
from sympy.polys.domains import QQ
import gen_elim
from test_methods import load

mp.mp.dps = 200
gen_elim.GF = lambda P: QQ
t0 = time.time()
names, nmain, eqs, _, _ = gen_elim.build(8, 7, verbose=True)
print(f"built (8,7) over QQ: {len(names)} unknowns, {len(eqs)} polynomials, "
      f"max terms {max(len(q.terms()) for q in eqs)}, {time.time()-t0:.0f} s", flush=True)
for mf in sys.argv[2:]:
    A, b, _ = load(mf)
    val = []
    for nm in names:
        if nm.startswith("c"):
            i = int(nm[1:]); val.append(sum(A[i - 1]))
        elif nm.startswith("b"):
            val.append(b[int(nm[1:]) - 1])
        else:
            i, j = map(int, nm[1:].split("_")); val.append(A[i - 1][j - 1])
    res = []
    for q in eqs:
        tot = mp.mpf(0)
        for mon, cf in q.terms():
            v = mp.mpf(int(cf.numerator)) / int(cf.denominator)
            for x, e in zip(val, mon):
                if e:
                    v *= x ** e
            tot += v
        res.append(abs(tot))
    print(f"  at {os.path.basename(mf)}: max |value| over {len(res)} polynomials = {float(max(res)):.1e}", flush=True)
