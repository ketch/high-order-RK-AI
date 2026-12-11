"""degmulti.py SYSFILE PRIME OUT.sing [maxchart]
Degree modulo PRIME of the closure of the system in (P^1)^n (each unknown its own P^1, homogenized
with its own degree over Q in that unknown), by charts:
 for every subset T of the unknowns, chart C_T replaces x_i (i in T) by x_i' = 1/x_i (exponent
 e -> d_i - e, d_i = degree of the polynomial in x_i over Q);  L_T = vdim(I_T) - vdim(sat(I_T, <x_i', i in T>))
 = sum of the multiplicities of the points with exactly the unknowns in T at infinity.
 X_p is finite iff every chart ideal is zero-dimensional; then deg X_p = sum_T L_T.
Writes a Singular script; 'extra' lines are ignored.  Polynomials are read with sympy (small systems)."""
import sys, itertools
import sympy as S
sysfile, prime, out = sys.argv[1:4]
lines = [l for l in open(sysfile) if l.strip() and not l.strip().startswith('#')]
vn = lines[0].split(':', 1)[1].split()
xs = S.symbols(vn)
polys = []
for l in lines[1:]:
    nm, ex = l.split(':', 1)
    if nm.strip().startswith('extra'):
        continue
    polys.append(S.Poly(S.sympify(ex.strip().replace('^', '**')), *xs))
n = len(xs)
def fmt(terms):
    s = []
    for mon, c in terms:
        t = str(c)
        for v, e in zip(vn, mon):
            if e:
                t += '*%s^%d' % (v, e)
        s.append(t)
    r = '+'.join(s).replace('+-', '-')
    assert '(' not in r and '/' not in r
    return r
with open(out, 'w') as fh:
    fh.write('LIB "elim.lib"; option(redSB);\nring r=%s,(%s),dp;\nint tot=0; int fin=1; int va,vb; ideal I,G,Sa;\n' % (prime, ','.join(vn)))
    for k in range(n + 1):
        for T in itertools.combinations(range(n), k):
            gens = []
            for P in polys:
                d = P.degree_list()
                terms = []
                for mon, c in P.terms():
                    m2 = tuple((d[i] - mon[i]) if i in T else mon[i] for i in range(n))
                    terms.append((m2, c))
                gens.append(fmt(terms))
            Tn = '[' + ','.join(vn[i] for i in T) + ']'
            fh.write('I=%s;\nG=std(I);\n' % ',\n'.join(gens))
            fh.write('if (dim(G)>0) { "chart %s: dim", dim(G), "  -> X_p is NOT finite"; fin=0; }\n' % Tn)
            if T:
                fh.write('else { Sa=std(sat(G,ideal(%s))); va=vdim(G); vb=vdim(Sa); if (dim(G)<0) {va=0;} if (dim(Sa)<0) {vb=0;} "chart %s: vdim", va, " exactly these at infinity:", va-vb; tot=tot+va-vb; }\n'
                         % (','.join(vn[i] for i in T), Tn))
            else:
                fh.write('else { va=vdim(G); if (dim(G)<0) {va=0;} "affine chart: vdim", va; tot=tot+va; }\n')
    fh.write('if (fin) { "p=%s: X_p finite in (P^1)^%d, deg X_p =", tot; } else { "p=%s: X_p infinite"; }\nquit;\n' % (prime, n, prime))
