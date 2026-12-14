# Negative control input: C.txt with the coefficient of k^415 X^0 increased by 1 (layout "Xmajor": line j*421 + i + 1
# holds the coefficient of k^i X^j). At k = infinity (t = 1/k) this adds t^5 to the coefficient of y^0 at the centre
# (infinity, 1), which keeps the fibre multiplicity 6 there but changes the branches.
# Usage: python3 make_perturbed.py data/C.txt data/C_perturbed.txt
import sys
L = open(sys.argv[1]).read().split()
assert len(L) == 421 * 325
i, j = 415, 0
n = j * 421 + i
L[n] = str(int(L[n]) + 1)
open(sys.argv[2], "w").write("\n".join(L) + "\n")
