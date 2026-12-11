"""Zhang's real 11-stage DIRK method of order 10 (rebuilt in realization/moderate/dirk/seed10.py from his exact
coefficients): type at both ends, caterpillar conditions, dimension profiles d_k, dh_k and per-stage orders.
It is a DIRK (10, 11), the partner of an explicit (8, 10) method, which does not exist even for linear problems
(writeup/proof/short_proofs.tex, Theorem "Order 8 needs at least 11 stages").
Usage (repository root): python3 realization/erk_dirk_map/zhang10.py
"""
import sys
from pathlib import Path

import mpmath as mp

ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(ROOT / "realization" / "moderate" / "dirk"))
sys.path.insert(0, str(ROOT / "figures" / "structure"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
import seed10  # noqa: E402
import rkstruct as R  # noqa: E402
from profiles import analyse  # noqa: E402
import vardim as V  # noqa: E402

mp.mp.dps = 80
A, b = seed10.load()
s = 11
c = [sum(A[i, j] for j in range(s)) for i in range(s)]
print("c   ", [mp.nstr(x, 8) for x in c])
print("diag", [mp.nstr(A[i, i], 8) for i in range(s)])
print("b   ", [mp.nstr(x, 8) for x in b])
print("last column of A:", [mp.nstr(A[i, s - 1], 5) for i in range(s)])
# caterpillar conditions through order 10, own code (vardim.words / exact_value use Fractions; recompute in mp)
worst = 0
for w in V.words(10):
    v = [mp.mpf(1)] * s
    f = {0: mp.mpf(1)}
    for ch in reversed(w):
        if ch == "A":
            v = [sum(A[i, j] * v[j] for j in range(s)) for i in range(s)]
            f = {k + 1: q / (k + 1) for k, q in f.items()}
        else:
            v = [c[i] * v[i] for i in range(s)]
            f = {k + 1: q for k, q in f.items()}
    val = sum(q / (k + 1) for k, q in f.items())
    worst = max(worst, abs(sum(b[i] * v[i] for i in range(s)) - val))
print("caterpillar conditions of orders 1..10, largest defect:", mp.nstr(worst, 3))
# write a tableau file in the layout 'a i j value' / 'b i value' (fixed point needs decimal strings)
out = Path(__file__).resolve().parent / "methods" / "zhang_dirk_s11_p10.txt"
if not out.exists():
    with open(out, "w") as fh:
        fh.write("# D. K. Zhang's real DIRK method of order 10 with 11 stages, evaluated at 80 digits by\n")
        fh.write("# realization/moderate/dirk/seed10.py from his exact coefficients (data/zhang_dirk10_11.json there).\n")
        fh.write(f"# caterpillar conditions through order 10: largest defect {mp.nstr(worst, 3)}\n")
        for i in range(s):
            for j in range(i + 1):
                if A[i, j] != 0:
                    fh.write(f"a {i + 1} {j + 1} {mp.nstr(A[i, j], 75)}\n")
        for i in range(s):
            fh.write(f"b {i + 1} {mp.nstr(b[i], 75)}\n")
r = analyse("zhang10", str(out.relative_to(ROOT)), 11, 10, "DIRK", 70)
for k in ("d", "dh", "own", "comb", "combh", "impl"):
    print(k, r[k])
print("c_1, c_n, a_11, a_nn", r["c1"], r["cn"], r["a11"], r["ann"], "gap", r["gap"])
