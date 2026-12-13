"""Exact (over Q) exclusion of finite base-point sets with Singular.

For a finite set given by a prime ideal I in Q[a,b] (from sing/dec*.out), the A2 one-end system at the shape(s)
over it is written in the ring Q[c,w,y,l,a,b] and a Groebner basis of
   I + (flag-pair shape or pencil with tail T(l)) + (Phi(c), 21 node minors N(c,w), division D'(c,w))
     + (y*c*w*(1-w)*f_1*f_5 - 1)
is computed.  Result 1 means no solution with c w (1-w) f_1 f_5 != 0 over the algebraic closure of Q [X].
Mode 'flag': f = B_k h - A_k q for the first pair k with B_k not in I (all pairs are proportional on the flag locus;
if every B_k is in I the shape is q, and q_5 = 0).  Mode 'pencil': f = h + l q with T(l) = det[Q(f), J^2 q].
"""
import json, os, sys
import sympy as sp
from e1_singular import read, intpoly
from a2lib import EXC, KCOEF, GINV

a, b = sp.symbols('a b')
PS = lambda s: sp.sympify(s.replace('^', '**'))


def sing_poly(e):
    e = sp.expand(e)
    if e == 0:
        return '0'
    syms = sorted(e.free_symbols, key=str)
    if not syms:
        c = sp.Rational(e)
        return '(%d/%d)' % (c.p, c.q) if c.q != 1 else '(%d)' % c.p
    P = sp.Poly(e, *syms)
    out = []
    for m, c in zip(P.monoms(), P.coeffs()):
        c = sp.Rational(c)
        mon = '*'.join('%s^%d' % (v, k) for v, k in zip(P.gens, m) if k)
        cs = '(%d/%d)' % (c.p, c.q) if c.q != 1 else '(%d)' % c.p
        out.append(cs + ('*' + mon if mon else ''))
    return '+'.join(out)


def script(name, i, flag, ideal_polys, mode):
    d = read('data/chart%d_%s.txt' % (i, flag))
    L = ['ring r = 0,(c,w,y,l,a,b),dp;', 'option(redSB);', 'int j; int k;']
    L.append('ideal I = %s;' % ', '.join(sing_poly(PS(p) if isinstance(p, str) else p) for p in ideal_polys))
    L.append('I = std(I); print("@DIMI " + string(dim(I) - 4));')   # c,w,y,l free
    L.append('poly h(1..5); poly q(1..5);')
    for j in range(5):
        L.append('h(%d) = reduce(%s, I); q(%d) = reduce(%s, I);' % (j + 1, sing_poly(PS(d['h'][j + 1])), j + 1, sing_poly(PS(d['q'][j + 1]))))
    L.append('poly f(1..5);')
    if mode == 'flag':
        n = len(d['A'])
        L.append('poly Ak; poly Bk; int found = 0;')
        for k in range(n):
            L.append('if (found == 0) { Ak = reduce(%s, I); Bk = reduce(%s, I); if (Bk != 0) { found = %d; } }'
                     % (sing_poly(PS(d['A'][k])), sing_poly(PS(d['B'][k])), k + 1))
        L.append('print("@PAIR " + string(found));')
        L.append('if (found == 0) { for (j=1;j<=5;j++) { f(j) = q(j); } } else { for (j=1;j<=5;j++) { f(j) = reduce(Bk*h(j) - Ak*q(j), I); } }')
    else:
        L.append('for (j=1;j<=5;j++) { f(j) = h(j) + l*q(j); }')
    # Q(f) and its signed maximal minors
    L.append('matrix Q[7][6]; for (j=1;j<=5;j++) { Q[j,1] = f(j); Q[j+1,2] = f(j); Q[j+2,3] = f(j); '
             'Q[j+1,4] = f(j)/(j+1); Q[j+2,5] = f(j)/(j+1); Q[j+2,6] = f(j)/((j+1)*(j+2)); }')
    L.append('poly M(1..7); matrix S[6][6]; int ii; int rr;')
    L.append('for (k=1;k<=7;k++) { rr = 0; for (ii=1;ii<=7;ii++) { if (ii != k) { rr++; for (j=1;j<=6;j++) { S[rr,j] = Q[ii,j]; } } } '
             'M(k) = reduce((-1)^(k-1) * det(S), I); }')
    L.append('int allzero = 1; for (k=1;k<=7;k++) { if (M(k) != 0) { allzero = 0; } } print("@RANKLOSS_IDENTICALLY " + string(allzero));')
    L.append('poly Phi = 0; list KC = %s; for (k=1;k<=7;k++) { Phi = Phi + KC[k]*M(k)*c^(k-1); }' % ('list(' + ','.join(str(x) for x in KCOEF) + ')'))
    # node minors: columns (ct-w) f, t (ct-w) f, (ct-w) Jf, J^2 f, K(ct)/c
    L.append('matrix N[7][5]; poly g1; poly g2; poly g3;')
    L.append('for (ii=1;ii<=7;ii++) { '
             'if (ii>=2 && ii<=6) { g1 = f(ii-1); } else { g1 = 0; } '      # coefficient t^ii of t f
             'if (ii>=3) { g2 = f(ii-2); } else { g2 = 0; } '               # t^ii of t^2 f
             'if (ii>=3 && ii<=7) { g3 = f(ii-2)/(ii-1); } else { g3 = 0; } '  # t^ii of t J f
             'poly e0; if (ii<=5) { e0 = f(ii); } else { e0 = 0; } '
             'poly e1; if (ii>=2 && ii<=6) { e1 = f(ii-1)/ii; } else { e1 = 0; } '   # t^ii of J f
             'N[ii,1] = c*g1 - w*e0; N[ii,2] = c*g2 - w*g1; N[ii,3] = c*g3 - w*e1; '
             'if (ii>=3) { N[ii,4] = f(ii-2)/((ii-1)*ii); } N[ii,5] = KC[ii]*c^(ii-1); kill e0; kill e1; }')
    L.append('ideal NM = minor(N, 5);')
    # division: u = Ginv psi, psi_j = M_j c^(j-1); D' = sum_k u_k (1-w)^(k-1)
    G = [[int(GINV[r, s]) for s in range(6)] for r in range(6)]
    L.append('poly Dp = 0; poly uk;')
    for r in range(6):
        L.append('uk = ' + '+'.join('(%d)*M(%d)*c^%d' % (G[r][s], s + 1, s) for s in range(6)) + '; Dp = Dp + uk*(1-w)^%d;' % r)
    L.append('ideal J = I, Phi, NM, Dp, y*c*w*(1-w)*f(1)*f(5) - 1;')
    if mode == 'pencil':
        L.append('matrix T[7][7]; for (ii=1;ii<=7;ii++) { for (j=1;j<=6;j++) { T[ii,j] = Q[ii,j]; } } '
                 'for (j=1;j<=5;j++) { T[j+2,7] = q(j)/((j+1)*(j+2)); } poly Tl = reduce(det(T), I); '
                 'print("@TAILZERO " + string(Tl == 0)); J = J, Tl;')
    L.append('option(prot); J = std(J); option(noprot);')
    L.append('print("@RESULT " + string(J));')
    L.append('quit;')
    open('sing/%s.sing' % name, 'w').write('\n'.join(L) + '\n')


if __name__ == '__main__':
    jobs = []
    sets = json.load(open('exact_sets.json'))
    for s in sets:
        script(s['name'], s['chart'], s['flag'], s['ideal'], s['mode'])
        jobs.append(s['name'])
    print(' '.join(jobs))
