"""Write each solution of a .sol file (from search.py or ns_dirk.jl) as a tableau file in the 'a i j value' / 'b i value'
layout with a # header (source, residual over all rooted trees through order p recomputed here).

usage: python3 sol2files.py p s in.sol outdir prefix
Output names: outdir/{prefix}_{k}.txt with k = index of the solution in the file.
"""
import sys, os
import numpy as np
from dirk_eval import DirkEval

p, s, fin, outdir, prefix = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], sys.argv[4], sys.argv[5]
E = DirkEval(s, p)
hdr = None; k = 0
for l in open(fin):
    if l.startswith('#'):
        hdr = l[1:].strip()
        continue
    x = np.array(list(map(float, l.split())))
    res = np.linalg.norm(E(x, False))
    A, b = E.unpack(x)
    fn = os.path.join(outdir, '%s_%d.txt' % (prefix, k))
    with open(fn, 'w') as f:
        f.write('# DIRK (A lower triangular incl. diagonal), %d stages, order %d, double precision. Source: '
                'realization/dirk/low_c1/%s, entry %d (%s).\n' % (s, p, fin.split('low_c1/')[-1], k, hdr))
        f.write('# residual 2-norm of gamma(t) b.Phi(t) - 1 over all rooted trees through order %d: %.2e '
                '(entries near singular points may be accurate only to ~1e-6). a_11 = c_1 = %.6g.\n' % (p, res, A[0, 0]))
        for i in range(s):
            for j in range(i + 1):
                f.write('a %d %d %.17g\n' % (i + 1, j + 1, A[i, j]))
        for i in range(s):
            f.write('b %d %.17g\n' % (i + 1, b[i]))
    k += 1
print(k, 'files written to', outdir)
