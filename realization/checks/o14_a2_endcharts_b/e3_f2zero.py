"""Singular: for the F2 charts, the common zeros of (A_0/G0, B_0/G0) (points where the chosen shape
f* = (B_0/G0) h - (A_0/G0) q vanishes); printed as minimal associated primes (ordinary) or a standard basis."""
import sympy as sp
from e1_singular import read, intpoly

a, b = sp.symbols('a b')
for i in range(10):
    d = read('data/chart%d_F2.txt' % i)
    if d['cond'] is None:
        ring = 'ring r = 0,(a,b),dp;'; sub = lambda e: e; ordinary = True
    else:
        ordinary = False
        cond = sp.sympify(d['cond'].replace('^', '**'))
        if sp.degree(cond, a) == 1:
            av = sp.solve(cond, a)[0]; ring = 'ring r = 0,(b),dp;'; sub = lambda e: sp.expand(e.subs(a, av))
        else:
            ring = 'ring r = (0,a),(b),dp; minpoly = %s;' % d['cond']; sub = lambda e: e
    A_ = sub(sp.sympify(d['A'][0].replace('^', '**'))); B_ = sub(sp.sympify(d['B'][0].replace('^', '**')))
    dk = 1
    for e in (A_, B_):
        if e != 0:
            for c in sp.Poly(e, a, b).coeffs():
                dk = sp.ilcm(dk, sp.Rational(c).q)
    L = ['LIB "primdec.lib";', ring, 'short = 0; option(redSB);',
         'poly A = %s; poly B = %s;' % (intpoly(A_ * dk), intpoly(B_ * dk)),
         'poly G0 = gcd(A, B); ideal I = A/G0, B/G0; ideal S = std(I);',
         'print("@DIM " + string(dim(S)));']
    if ordinary:
        L.append('list M = minAssGTZ(I); int k; for (k=1;k<=size(M);k++) { print("@ZERO " + string(M[k])); }')
    else:
        L.append('print("@STD " + string(S));')
    L.append('quit;')
    open('sing/f2zero%d.sing' % i, 'w').write('\n'.join(L) + '\n')
print('ok')
