# Dump a fitted characteristic array (325 x 14758, uint32, rows = powers of Y, columns = powers of k)
# to raw little-endian uint32 in C order, with a small header file giving the shape.
import sys
import numpy as np
a = np.load(sys.argv[1], mmap_mode="r")
assert a.ndim == 2
with open(sys.argv[2], "xb") as f:
    np.ascontiguousarray(a, dtype="<u4").tofile(f)
with open(sys.argv[2] + ".shape", "x") as f:
    f.write("%d %d\n" % a.shape)
