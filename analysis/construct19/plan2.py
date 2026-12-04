"""Constructor: block plan 2 (right columns first, D-side), opening fixed, at a C1 point."""
import sys
import mpmath as mp
mp.mp.dps = 50
from linsys import params_from_point
from fullsys import Full, from_point, var_names
from seqsolve import plan, run
par, b12, b14, x1, z, A, b = params_from_point(sys.argv[1])
V = from_point(A, b); full = Full(); names = var_names()
free = ["c2", "c3", "c5", "c6", "c7", "c8", "a65", "a87", "ga1", "a15_14", "a13_12", "x1_4", "z1"]
blocks = [free,
          ["a19_18"],
          ["a18_17", "a19_17", "x1_3"], ["g"],
          ["a17_16", "a18_16", "a19_16", "x1_2"],
          [f"a{i}_15" for i in range(16, 20)] + ["x1_1"] + [f"a{i}_14" for i in range(16, 20)] + ["b14"],
          [f"a{i}_13" for i in range(14, 20)] + ["x1_0"] + [f"a{i}_12" for i in range(14, 20)] + ["b12"],
          ["z0", "z2", "z3", "z4"]]
used = set(x for B in blocks for x in B)
blocks.append([x for x in names if x not in used])
rep = plan(full, V, blocks, check_affine=True)
