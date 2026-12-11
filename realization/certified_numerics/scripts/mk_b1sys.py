"""mk_b1sys.py POLYS LCD OUT ORDER : write a square branch-1 system file for solve_cert.jl.
ORDER: comma-separated names of the 4 equations (from W, Ds, Es, Xr, V); the remaining generator and
the nonzero factors c, Y, Y-c, lcD are written as 'extra' lines."""
import sys
polys, lcd, out, order = sys.argv[1:5]
P = {}
for line in open(polys):
    nm, ex = line.split(None, 1); P[nm] = ex.strip()
L = open(lcd).read().strip()
if L.startswith('lcD'):
    L = L.split(None, 1)[1]
eqs = order.split(',')
with open(out, 'w') as fh:
    fh.write('vars: X Y c b\n')
    for e in eqs:
        fh.write('%s: %s\n' % (e, P[e]))
    for e in ('W', 'Ds', 'Es', 'Xr', 'V'):
        if e not in eqs:
            fh.write('extra_%s: %s\n' % (e, P[e]))
    fh.write('extra_c: c\nextra_Y: Y\nextra_Ymc: Y-c\nextra_lcD: %s\n' % L)
