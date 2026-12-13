"""Exact decomposition of the opening/flag locus of each chart (Singular over Q, or over the chart field), with
machine-readable output (Singular option short=0), for the A2 one-end exclusion.

For chart i and flag F the script sing/dec{i}_{F}.sing prints, between markers,
  CONS   the gcd g of all consistency minors A_i B_j - A_j B_i (0 when all flag minors are proportional);
  For g = 0 (all F2 charts): the pair k=0, G0 = gcd(A_0,B_0), the shape f* = (B_0 h - A_0 q)/G0 with its
         polynomial content removed, and the factorization of the tail determinant T* = det[Q(f*), J^2 q];
  For g != 0: the factors of g, and for each factor C the first pair k with B_k != 0 modulo C and the shape
         f*_C = (B_k h - A_k q) with content removed;
  RESID  the minimal associated primes of the residual ideal (c_ij / g) (points off the curves; F4 only);
  PENC   the pencil ideal (all A_i, B_i): gcd of its generators (curve part) factorized, and the minimal
         associated primes of its saturation by that gcd (point part).
"""
import os, sys
import sympy as sp
from e1_singular import read, intpoly

a, b = sp.symbols('a b')


def script(i, flag):
    d = read('data/chart%d_%s.txt' % (i, flag))
    if d['cond'] is None:
        ring = 'ring r = 0,(a,b),dp;'
        sub = lambda e: e
        ordinary = True
    else:
        ordinary = False
        cond = sp.sympify(d['cond'].replace('^', '**'))
        if sp.degree(cond, a) == 1:
            av = sp.solve(cond, a)[0]
            ring = 'ring r = 0,(b),dp;'
            sub = lambda e: sp.expand(e.subs(a, av))
        else:
            ring = 'ring r = (0,a),(b),dp; minpoly = %s;' % d['cond']
            sub = lambda e: e
    P = lambda s: sub(sp.sympify(s.replace('^', '**')))
    n = len(d['A'])
    h = [P(d['h'][j]) for j in range(1, 6)]
    q = [P(d['q'][j]) for j in range(1, 6)]
    den = 1
    for e in h + q:
        if e != 0:
            for c in sp.Poly(e, a, b).coeffs():
                den = sp.ilcm(den, sp.Rational(c).q)
    L = ['LIB "primdec.lib";', 'LIB "elim.lib";', ring, 'option(redSB);', 'short = 0;', 'int i; int j; int k; int m;']
    L.append('poly A(0..%d); poly B(0..%d);' % (n - 1, n - 1))
    for k in range(n):
        A_, B_ = P(d['A'][k]), P(d['B'][k])
        dk = 1
        for e in (A_, B_):
            if e != 0:
                for c in sp.Poly(e, a, b).coeffs():
                    dk = sp.ilcm(dk, sp.Rational(c).q)
        L.append('A(%d) = %s; B(%d) = %s;' % (k, intpoly(A_ * dk), k, intpoly(B_ * dk)))
    L.append('poly h(1..5); poly q(1..5);')
    for j in range(5):
        L.append('h(%d) = %s; q(%d) = %s;' % (j + 1, intpoly(h[j] * den), j + 1, intpoly(q[j] * den)))
    L.append('proc shape(poly AA, poly BB) { poly ff(1..5); poly cf = 0; int jj; '
             'for (jj=1;jj<=5;jj++) { ff(jj) = BB*h(jj) - AA*q(jj); cf = gcd(cf, ff(jj)); } '
             'if (cf != 0) { for (jj=1;jj<=5;jj++) { ff(jj) = ff(jj)/cf; } } '
             'list LL = cf, ff(1), ff(2), ff(3), ff(4), ff(5); return(LL); }')
    L.append('proc tail(list S) { matrix M[7][7]; int jj; for (jj=1;jj<=5;jj++) { M[jj,1] = S[jj+1]; M[jj+1,2] = S[jj+1]; '
             'M[jj+2,3] = S[jj+1]; M[jj+1,4] = S[jj+1]/(jj+1); M[jj+2,5] = S[jj+1]/(jj+1); '
             'M[jj+2,6] = S[jj+1]/((jj+1)*(jj+2)); M[jj+2,7] = q(jj)/((jj+1)*(jj+2)); } return(det(M)); }')
    L.append('proc pr(string tag, poly p) { print("@" + tag + " " + string(p)); }')
    L.append('proc prf(string tag, list F) { int ii; for (ii=1;ii<=size(F[1]);ii++) { '
             'print("@" + tag + " " + string(F[2][ii]) + " :: " + string(F[1][ii])); } }')
    L.append('ideal C; poly g = 0;')
    L.append('for (i=0;i<%d;i++) { for (j=i+1;j<%d;j++) { C = C, A(i)*B(j)-A(j)*B(i); } }' % (n, n))
    L.append('C = simplify(C, 2); for (i=1;i<=ncols(C);i++) { g = gcd(g, C[i]); }')
    L.append('pr("CONS", g);')
    L.append('list S; poly G0; list FT;')
    L.append('if (g == 0) {')
    L.append('  G0 = gcd(A(0), B(0)); pr("G0", G0); prf("G0FAC", factorize(G0, 2));')
    L.append('  S = shape(A(0)/G0, B(0)/G0); pr("FCONTENT", S[1]); for (j=1;j<=5;j++) { pr("FSTAR " + string(j), S[j+1]); }')
    L.append('  FT = factorize(tail(S), 2); prf("TAILFAC", FT);')
    L.append('} else {')
    L.append('  list FG = factorize(g, 2); prf("CONSFAC", FG);')
    L.append('  for (m=1;m<=size(FG[1]);m++) { ideal Cm = std(FG[1][m]);')
    L.append('    for (k=0;k<%d;k++) { if (reduce(B(k), Cm) != 0) { break; } }' % n)
    L.append('    if (k < %d) { S = shape(A(k), B(k)); pr("CURVE " + string(m) + " PAIR " + string(k) + " CONTENT", S[1]); ' % n)
    L.append('      for (j=1;j<=5;j++) { pr("CURVE " + string(m) + " FSTAR " + string(j), S[j+1]); } }')
    L.append('    else { pr("CURVE " + string(m) + " ALLB0", FG[1][m]); } }')
    L.append('  ideal R; for (i=1;i<=ncols(C);i++) { R[i] = C[i] / g; }')
    if ordinary:
        L.append('  list MR = minAssGTZ(R); for (i=1;i<=size(MR);i++) { print("@RESID " + string(i) + " " + string(MR[i])); }')
    else:
        L.append('  ideal Rs = std(R); print("@RESIDSTD " + string(Rs));')
    L.append('}')
    L.append('ideal PP; for (i=0;i<%d;i++) { PP = PP, A(i), B(i); } PP = simplify(PP,2);' % n)
    L.append('poly gP = 0; for (i=1;i<=ncols(PP);i++) { gP = gcd(gP, PP[i]); } pr("PENCGCD", gP); prf("PENCFAC", factorize(gP, 2));')
    L.append('ideal PQ = sat(PP, gP); PQ = std(PQ); print("@PENCPTDIM " + string(dim(PQ)));')
    if ordinary:
        L.append('list MP = minAssGTZ(PQ); for (i=1;i<=size(MP);i++) { print("@PENCPT " + string(i) + " " + string(MP[i])); }')
    else:
        L.append('print("@PENCPTSTD " + string(PQ));')
    L.append('quit;')
    open('sing/dec%d_%s.sing' % (i, flag), 'w').write('\n'.join(L) + '\n')


if __name__ == '__main__':
    for i in range(10):
        for flag in ('F2', 'F4'):
            script(i, flag)
    print('written')
