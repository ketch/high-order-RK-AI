"""loc_elim.py CHAR OUT.sing : Singular script eliminating (y, s, beta) from the six local rows
(README Sec. 9, gen_bb2.local_rows with f_1 = 1) over the field of characteristic CHAR (0 = Q);
writes the generators of the elimination ideal in (f2..f6, z) to OUT.txt."""
import sys
import gen_bb2 as G
from math import gcd
ch, out = int(sys.argv[1]), sys.argv[2]
f, c, Y, X = G.endvars('Ia', 'F')
g = G.G
rows = G.local_rows_raw(f, g['z'], g['y'], g['s'], g['be'])
polys = []
for e in rows:
    den = 1
    for q in e.coeffs():
        den = den*int(q.denominator)//gcd(den, int(q.denominator))
    polys.append(e*den)
V, txt = G.ms_text(polys, ch)
lines = txt.splitlines()
s = 'ring r=%d,(%s),(dp(3),dp(6));\noption(redSB);\nideal I=%s;\n' % (ch, 'y,s,be,' + ','.join(v for v in V if v not in ('y', 's', 'be')), ' '.join(lines[2:]))
s += 'int t=rtimer; ideal E=eliminate(I,y*s*be); "seconds", rtimer-t; ideal SE=std(E); "dim", dim(SE), "size", size(SE), "degrees:"; int i; for(i=1;i<=size(SE);i++){ deg(SE[i]); }\n'
s += 'write(":w %s.txt", SE);\nquit;\n' % out
open(out + '.sing', 'w').write(s)
print(V)
