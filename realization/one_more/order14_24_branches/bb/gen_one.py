"""One-end B system: local identity + state relations at a single end (gen_bb2.py, end 'F').
Usage: python3 gen_one.py STATE SAT CHAR [z=VALUE] > file.ms"""
import sys
import gen_bb2 as G
st, sat, char = sys.argv[1], sys.argv[2], int(sys.argv[3])
zval = None
for a in sys.argv[4:]:
    if a.startswith('z='):
        zval = int(a[2:])
f, c, Y, X = G.endvars(st, 'F')
g = G.G
z, y, s, be = g['z'], g['y'], g['s'], g['be']
eqs = G.state_eqs(st, G.moments(f), c, Y, X) + G.local_rows(f, z, y, s, be)
u1 = G.at0(G.der(G.padd(G.Dop(f, z), G.pscale(f, s))))
NZ = {'c': [c], 'Y': [v for v in (Y, Y and Y - c) if v is not None], 'node': [z - y], 'der2': [u1]}
ti = 0
for gname in ([] if sat == 'none' else sat.split(',')):
    for h in NZ[gname]:
        eqs.append(G.GENS[len(G.NAMES) + ti]*h - 1); ti += 1
if zval is not None:
    eqs.append(z - zval)
from math import gcd
out = []
for e in eqs:
    den = 1
    for q in e.coeffs():
        den = den*int(q.denominator)//gcd(den, int(q.denominator))
    out.append(e*den)
V, txt = G.ms_text(out, char)
sys.stdout.write(txt)
print('# one end', st, 'vars', V, file=sys.stderr)
