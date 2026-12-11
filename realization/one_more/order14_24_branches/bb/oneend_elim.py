"""oneend_elim.py STATE P OUT.sing : Singular script eliminating (y, s, beta, opening variables)
from the one-end system {local identity, state relations} (gen_bb2.py, end F) modulo P; reports the
dimension and degree data of the projection to (f2..f6, z)."""
import sys
import gen_bb2 as G
st, p, out = sys.argv[1], int(sys.argv[2]), sys.argv[3]
f, c, Y, X = G.endvars(st, 'F')
g = G.G
eqs = G.state_eqs(st, G.moments(f), c, Y, X) + G.local_rows(f, g['z'], g['y'], g['s'], g['be'])
from math import gcd
polys = []
for e in eqs:
    den = 1
    for q in e.coeffs():
        den = den*int(q.denominator)//gcd(den, int(q.denominator))
    polys.append(e*den)
V, txt = G.ms_text(polys, p)
lines = txt.splitlines()
elim = [v for v in V if v in ('y', 's', 'be', 'cF', 'YF', 'XF')]
s = 'ring r=%d,(%s),dp;\noption(redSB);\nideal I=%s;\n' % (p, lines[0], ' '.join(lines[2:]))
s += 'int t=rtimer; ideal E=eliminate(I,%s); "seconds", rtimer-t; ideal SE=std(E); "dim (f2..f6,z incl.)", dim(SE), "size", size(SE), "max degree", maxdeg1(SE);\nquit;\n' % '*'.join(elim)
open(out, 'w').write('LIB "general.lib";\n' + s)
print(V, elim)
