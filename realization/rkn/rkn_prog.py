"""Export the RKN order conditions as a 'tree program' for rkn_ns.jl.
Usage: python3 rkn_prog.py p lin|full out.txt
Format: first line 'ntrees ncond'; then one line per tree (children before parents):
  k nkids kid_1 .. kid_m dflag drhs bflag brhs     (1-based tree indices; rhs as floats with 17 digits;
  dflag = 1 if the d-condition is used, bflag = 1 if the b-condition (rho <= p-1) is used)"""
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
        f.write(f'{k} {len(kids)} ' + ' '.join(str(idx[s]) for s in kids) + f' 1 {float(rhs_d(t))!r} {bf} {float(rhs_b(t))!r}\n')
