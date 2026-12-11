"""Export the RKN order conditions as a tree program with EXACT right-hand sides (for refine_bf.jl).
Same layout as ../rkn_prog.py, but drhs and brhs are written as fractions 'num/den'.
Usage: python3 rkn_prog_exact.py p lin|full out.txt   (run with ../ on the Python path, or with rkn_trees.py alongside)
Format: first line 'ntrees ncond'; then one line per tree (children before parents):
  k nkids kid_1 .. kid_m dflag drhs bflag brhs
"""
import sys
from rkn_trees import trees_upto, rho, rhs_d, rhs_b, is_linear
p = int(sys.argv[1]); lin = sys.argv[2] == 'lin'
trees = [t for t in trees_upto(p) if is_linear(t) or not lin]
idx = {t: i + 1 for i, t in enumerate(trees)}
ncond = sum(1 + (rho(t) <= p - 1) for t in trees)
with open(sys.argv[3], 'w') as f:
    f.write(f'{len(trees)} {ncond}\n')
    for t in trees:
        k, kids = t
        bf = 1 if rho(t) <= p - 1 else 0
        rd, rb = rhs_d(t), rhs_b(t)
        f.write(f'{k} {len(kids)} ' + ' '.join(str(idx[s]) for s in kids)
                + f' 1 {rd.numerator}/{rd.denominator} {bf} {rb.numerator}/{rb.denominator}\n')
