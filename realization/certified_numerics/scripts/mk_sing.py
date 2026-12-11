"""Write Singular input with the branch-1 polynomials (W, Ds, Es, Xr, V) and lc_Y(D).
Usage: python3 mk_sing.py POLYS LCD OUT PRIME TAILFILE
The tail file (Singular code) is appended; it may use I (ideal of the five), W,Ds,Es,Xr,V, lcD, m."""
import sys
polys, lcd, out, prime, tail = sys.argv[1:6]
P = {}
for line in open(polys):
    nm, ex = line.split(None, 1)
    P[nm] = ex.strip()
L = open(lcd).read().strip()
if L.startswith('lcD'):
    L = L.split(None, 1)[1]
for s in list(P.values()) + [L]:
    assert '(' not in s and '/' not in s
with open(out, 'w') as fh:
    fh.write('LIB "elim.lib"; LIB "primdec.lib";\n')
    fh.write('ring r=%s,(X,Y,c,b),dp;\noption(redSB);\n' % prime)
    for nm in ('W', 'Ds', 'Es', 'Xr', 'V'):
        fh.write('poly %s=%s;\n' % (nm, P[nm]))
    fh.write('poly lcD=%s;\n' % L)
    fh.write('ideal I=W,Ds,Es,Xr,V;\npoly m=c*Y*(Y-c)*lcD;\n')
    fh.write(open(tail).read())
