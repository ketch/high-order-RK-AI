"""Write Singular scripts for the exact decomposition of the flag locus of each chart/flag (over Q, or over the
chart's number field in exceptional charts):
  g      = gcd of all consistency minors A_i B_j - A_j B_i (candidate curves), factorized;
  resid  = ideal of the quotients c_ij / g: its dimension and points (isolated base points off the curves);
  pencil = ideal (A_i, B_i): its dimension and minimal associated primes (fixed pencils).
Usage: python3 e1_singular.py  -> sing/chart{i}_{flag}.sing
"""
import os, re
import sympy as sp

os.makedirs('sing', exist_ok=True)


def read(fn):
    d = {'h': {}, 'q': {}, 'A': {}, 'B': {}, 'guard': [], 'cond': None}
    for line in open(fn):
        parts = line.split(' ', 2) if line[0] in 'hqAB' else line.split(' ', 1)
        if parts[0] in ('h', 'q', 'A', 'B'):
            d[parts[0]][int(parts[1])] = parts[2].strip()
        elif parts[0] == 'guard':
            d['guard'].append(parts[1].strip())
        elif parts[0] == 'cond':
            d['cond'] = parts[1].strip()
    return d


def intpoly(e):
    a, b = sp.symbols('a b')
    e = sp.expand(e)
    if e == 0:
        return '0'
    P = sp.Poly(e, a, b)
    out = []
    for m, c in zip(P.monoms(), P.coeffs()):
        assert sp.Rational(c).q == 1
        mon = '*'.join('%s^%d' % (v, k) for v, k in zip(('a', 'b'), m) if k)
        out.append('(%s)%s' % (c, ('*' + mon) if mon else ''))
    return '+'.join(out)


def script(i, flag):
    d = read('data/chart%d_%s.txt' % (i, flag))
    n = len(d['A'])
    a, b = sp.symbols('a b')
    if d['cond'] is None:
        ring = 'ring r = 0,(a,b),dp;'
        sub = lambda s: s
    else:
        cond = sp.sympify(d['cond'].replace('^', '**'))
        if sp.degree(cond, a) == 1:
            av = sp.solve(cond, a)[0]
            ring = 'ring r = 0,(b),dp;'
            sub = lambda s: str(sp.expand(sp.sympify(s.replace('^', '**')).subs(a, av))).replace('**', '^')
        else:
            # quadratic: number field Q(a), a root of cond
            ring = 'ring r = (0,a),(b),dp; minpoly = %s;' % d['cond']
            sub = lambda s: s
    L = ['LIB "primdec.lib";', ring, 'option(redSB);', 'int i; int j;']
    L.append('poly A(0..%d); poly B(0..%d);' % (n - 1, n - 1))
    for k in range(n):
        # clear denominators of the pair (A_k, B_k) by one common integer (this only scales the flag minor)
        A_ = sp.sympify(sub(d['A'][k]).replace('^', '**')); B_ = sp.sympify(sub(d['B'][k]).replace('^', '**'))
        den = 1
        for e in (A_, B_):
            if e != 0:
                for c in sp.Poly(e, a, b).coeffs():
                    den = sp.ilcm(den, sp.Rational(c).q)
        L.append('A(%d) = %s;' % (k, intpoly(A_ * den)))
        L.append('B(%d) = %s;' % (k, intpoly(B_ * den)))
    L.append('ideal C; poly g = 0;')
    L.append('for (i=0;i<%d;i++) { for (j=i+1;j<%d;j++) { C = C, A(i)*B(j)-A(j)*B(i); } }' % (n, n))
    L.append('C = simplify(C, 2);')
    L.append('for (i=1;i<=ncols(C);i++) { g = gcd(g, C[i]); }')
    L.append('"gcd g:"; g; "factorize g:"; factorize(g);')
    L.append('ideal R; for (i=1;i<=ncols(C);i++) { R[i] = C[i] / g; }')
    L.append('ideal Rs = std(R); "residual ideal dim:"; dim(Rs); "residual vdim:"; vdim(Rs);')
    if d['cond'] is None:
        L.append('"residual minAssGTZ:"; minAssGTZ(R);')
    else:
        L.append('"residual std:"; Rs;')
    L.append('ideal P; for (i=0;i<%d;i++) { P = P, A(i), B(i); } P = simplify(P,2);' % n)
    L.append('ideal Ps = std(P); "pencil ideal dim:"; dim(Ps);')
    if d['cond'] is None:
        L.append('"pencil minAssGTZ:"; minAssGTZ(P);')
    else:
        L.append('"pencil std:"; Ps;')
    L.append('quit;')
    open('sing/chart%d_%s.sing' % (i, flag), 'w').write('\n'.join(L) + '\n')


if __name__ == '__main__':
  for i in range(10):
    for flag in ('F2', 'F4'):
        if os.path.exists('data/chart%d_%s.txt' % (i, flag)):
            script(i, flag)
print(sorted(os.listdir('sing')))
