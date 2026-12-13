"""Exact degenerate point sets on a curve component (Singular over Q), in the four affine charts of P^1 x P^1:
  (a,b), (a,s) with s = 1/b, (r,b) with r = 1/a, (r,s).  For the chart polynomials C_ch and shape f_ch (homogenized
with the formal degrees of the spec), print the minimal associated primes of
  ZERO = (C_ch, f_1..f_5)            (points where the chosen shape vanishes) and
  RANK = (C_ch, M_1..M_7 of Q(f_ch)) (points where Q(f) has rank below six),
restricted to the points at infinity (s = 0 or r = 0) in the non-affine charts.
Usage: python3 e9_degsets.py spec_name ...  -> sing/deg_{name}.sing
"""
import json, sys
import sympy as sp

a, b, r, s = sp.symbols('a b r s')


def sing_poly(e):
    e = sp.expand(e)
    if e == 0:
        return '0'
    syms = sorted(e.free_symbols, key=str)
    if not syms:
        c = sp.Rational(e); return '(%d/%d)' % (c.p, c.q) if c.q != 1 else '(%d)' % c.p
    P = sp.Poly(e, *syms)
    out = []
    for m, c in zip(P.monoms(), P.coeffs()):
        c = sp.Rational(c)
        mon = '*'.join('%s^%d' % (v, k) for v, k in zip(P.gens, m) if k)
        out.append(('(%d/%d)' % (c.p, c.q) if c.q != 1 else '(%d)' % c.p) + ('*' + mon if mon else ''))
    return '+'.join(out)


def script(name):
    spec = json.load(open('specs/%s.json' % name))
    sw = spec.get('swap', False)
    T = lambda L: sum(sp.Rational(int(n), int(d)) * (a**(j if sw else i)) * (b**(i if sw else j)) for i, j, n, d in L)
    C = T(spec['curve']); fs = [T(x) for x in spec['fstar']]
    ma, nb = sp.degree(C, a), sp.degree(C, b)
    da = max(sp.degree(x, a) for x in fs); db = max(sp.degree(x, b) for x in fs)
    charts = {
        'ab': (C, fs, None),
        'as': (sp.expand(s**nb * C.subs(b, 1 / s)), [sp.expand(s**db * x.subs(b, 1 / s)) for x in fs], 's'),
        'rb': (sp.expand(r**ma * C.subs(a, 1 / r)), [sp.expand(r**da * x.subs(a, 1 / r)) for x in fs], 'r'),
        'rs': (sp.expand(r**ma * s**nb * C.subs({a: 1 / r, b: 1 / s})),
               [sp.expand(r**da * s**db * x.subs({a: 1 / r, b: 1 / s})) for x in fs], 'rs'),
    }
    L = ['LIB "primdec.lib";', 'option(redSB);', 'short = 0;', 'int j; int k;']
    for ch, (Cc, fc, inf) in charts.items():
        v1, v2 = ch[0], ch[1]
        L.append('ring R%s = 0,(%s,%s),dp;' % (ch, v1, v2))
        L.append('poly C = %s;' % sing_poly(Cc))
        L.append('poly f(1..5);')
        for j in range(5):
            L.append('f(%d) = reduce(%s, std(C));' % (j + 1, sing_poly(fc[j])))
        extra = {None: '', 's': ', s', 'r': ', r', 'rs': ', r*s'}[inf]
        L.append('ideal Z0 = C, f(1), f(2), f(3), f(4), f(5)%s;' % extra)
        L.append('list P0 = minAssGTZ(Z0); for (k=1;k<=size(P0);k++) { print("@%s ZERO " + string(P0[k])); }' % ch)
        L.append('matrix Q[7][6]; for (j=1;j<=5;j++) { Q[j,1] = f(j); Q[j+1,2] = f(j); Q[j+2,3] = f(j); '
                 'Q[j+1,4] = f(j)/(j+1); Q[j+2,5] = f(j)/(j+1); Q[j+2,6] = f(j)/((j+1)*(j+2)); }')
        L.append('ideal MM = minor(Q, 6); ideal SC = std(C); for (j=1;j<=ncols(MM);j++) { MM[j] = reduce(MM[j], SC); }')
        L.append('ideal Z1 = C, MM%s;' % extra)
        L.append('list P1 = minAssGTZ(Z1); for (k=1;k<=size(P1);k++) { print("@%s RANK " + string(P1[k])); }' % ch)
    L.append('quit;')
    open('sing/deg_%s.sing' % name, 'w').write('\n'.join(L) + '\n')


if __name__ == '__main__':
    for n in sys.argv[1:]:
        script(n)
    print('ok')
