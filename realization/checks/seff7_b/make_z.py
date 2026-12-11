"""Write the eobj.jl parameter vector (A strict lower row by row, b, beta on btrees) of a stored method.
Usage: python3 make_z.py method.txt s p fam out.txt"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import eob
FAMS = {'all': None, 'L3': lambda t: eob.leaves(t) <= 3, 'H3': lambda t: eob.height(t) <= 3}
fn, s, p, fam, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4], sys.argv[5]
ss, Ad, bd, betad = eob.read_method(fn)
assert ss == s
S = eob.System(s, p, fam=FAMS[fam])
z = [Ad.get((i, j), '0') for i in range(2, s + 1) for j in range(1, i)] + [bd[i] for i in range(1, s + 1)]
z += [betad.get(t, '0') for t in S.btrees]
open(out, 'w').write('\n'.join(z) + '\n')
