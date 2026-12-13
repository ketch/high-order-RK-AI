"""Generate a Singular script that, for each integer node w0 in a range, computes a Groebner
basis of the eight central forms in the affine chart h(f) = 1, k(g) = 1 over Z/p, its vector-space
dimension, and the multiplication matrices of the eight chart coordinates f2..f5, g2..g5
(column convention, row-major dense output).
Usage: python3 mk_nodes_sing.py p w_start w_end out.sing out.txt"""
import json, sys
p, a, b, sfile, ofile = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4], sys.argv[5]
import os; d = json.load(open(os.environ.get('CENTRAL', 'central.json')))
h, k = d['charts']['h'], d['charts']['k']
L = []
L.append(f'ring r = {p},(f2,f3,f4,f5,g2,g3,g4,g5),dp;')
L.append('option(redSB);')
L.append(f'link out = ":a {ofile}";')
L.append('proc forms(number w0) {')
L.append(f'  poly f1 = (1 - ({h[1]})*f2 - ({h[2]})*f3 - ({h[3]})*f4 - ({h[4]})*f5)/({h[0]});')
L.append(f'  poly g1 = (1 - ({k[1]})*g2 - ({k[2]})*g3 - ({k[3]})*g4 - ({k[4]})*g5)/({k[0]});')
L.append('  list F = f1,f2,f3,f4,f5; list Gg = g1,g2,g3,g4,g5;')
L.append('  ideal I; int i; int j; poly s;')
for n, C in enumerate(d['forms']):
    terms = []
    for i in range(5):
        for j in range(5):
            c0, c1, c2 = C[i][j]
            if (c0, c1, c2) != (0, 0, 0):
                terms.append(f'(({c0})+({c1})*w0+({c2})*w0^2)*F[{i+1}]*Gg[{j+1}]')
    L.append(f'  I[{n+1}] = ' + ' + '.join(terms) + ';')
L.append('  return(I);')
L.append('}')
L.append(f'int ww; for (ww = {a}; ww <= {b}; ww++) {{')
L.append('  ideal I = std(forms(ww));')
L.append('  int dm = vdim(I);')
L.append('  write(out, "node " + string(ww) + " " + string(dm));')
L.append('  if (dm == 70) {')
L.append('    ideal Bk = kbase(I);')
L.append('    int v; for (v = 1; v <= 8; v++) {')
L.append('      matrix Mx = coeffs(reduce(var(v)*Bk, I), Bk);')
L.append('      write(out, string(Mx));')
L.append('      kill Mx;')
L.append('    }')
L.append('    kill Bk; kill v;')
L.append('  }')
L.append('  kill I; kill dm;')
L.append('}')
L.append('close(out); quit;')
open(sfile, 'w').write('\n'.join(L) + '\n')
