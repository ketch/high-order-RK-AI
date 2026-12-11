"""components.py SYSFILE PRIME OUT.sing [v1,v2,...]: minimal associated primes (modulo PRIME) of the
system, in the affine chart, or in the chart where the listed unknowns are replaced by their
reciprocals (exponent e -> d - e, d = degree in that unknown); with dimensions."""
import sys
import sympy as S
sysfile, prime, out = sys.argv[1:4]
T = sys.argv[4].split(',') if len(sys.argv) > 4 else []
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
    fh.write('LIB "primdec.lib"; option(redSB);\nring r=%s,(%s),dp;\nideal I=%s;\n' % (prime, ','.join(vn), ',\n'.join(gens)))
    fh.write('"chart (reciprocal unknowns): %s";\n' % ','.join(T))
    fh.write('list L=minAssGTZ(I); int i; for (i=1;i<=size(L);i++) { "component", i, "dim", dim(std(L[i])); if (dim(std(L[i]))>0) { L[i]; } else { "  vdim", vdim(std(L[i])); } }\nquit;\n')
