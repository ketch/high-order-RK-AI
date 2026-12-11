"""chart_sing.py SYSFILE OUT.sing CHARTVARS TAILFILE: Singular input over Q (characteristic 0) with the
system in the chart of (P^1)^n where CHARTVARS (comma-separated) are replaced by their reciprocals
(written with the same names); the ideal is I; TAILFILE is appended."""
import sys
import sympy as S
sysfile, out, T, tail = sys.argv[1], sys.argv[2], sys.argv[3].split(','), sys.argv[4]
lines = [l for l in open(sysfile) if l.strip() and not l.strip().startswith('#')]
vn = lines[0].split(':', 1)[1].split()
xs = S.symbols(vn)
gens = []
for l in lines[1:]:
    nm, ex = l.split(':', 1)
    if nm.strip().startswith('extra'):
        continue
    P = S.Poly(S.sympify(ex.strip().replace('^', '**')), *xs)
    d = P.degree_list()
    terms = []
    for mon, c in P.terms():
        t = str(c)
        for i, v in enumerate(vn):
            e = (d[i] - mon[i]) if v in T else mon[i]
            if e:
                t += '*%s^%d' % (v, e)
        terms.append(t)
    gens.append('+'.join(terms).replace('+-', '-'))
with open(out, 'w') as fh:
    fh.write('LIB "primdec.lib"; option(redSB);\nring r=0,(%s),dp;\nideal I=%s;\n' % (','.join(vn), ',\n'.join(gens)))
    fh.write(open(tail).read())
