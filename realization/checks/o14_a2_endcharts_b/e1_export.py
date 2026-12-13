"""Export, for each chart and flag, the opening data and the flag coefficients A_i, B_i (flag minors
m_i = A_i + lambda B_i) as polynomials over Q in (a, b), for Singular (exact decomposition) and Julia (mod p).

Output: data/chart{i}_{flag}.txt with lines
  h j <poly>        (coefficient of t^j in h, j = 1..5)
  q j <poly>        (coefficient of t^j in q)
  A i <poly> / B i <poly>
  guard <poly>      (opening nonzero factors and cofactor content; exceptional charts: also 'cond <poly>')
Polynomials are written with ^ and * (sympy expanded form, rational coefficients).
"""
import os, sys, json
import sympy as sp
from a2lib import *

lam = sp.symbols('lam')
ROOT = os.environ.get('CGPT_INTERIOR', '../../../cgpt/order14-24/interior')


def wr(e):
    return str(sp.expand(e)).replace('**', '^')


def flag_coeffs(flag, hl, ql):
    h, q = poly(hl), poly(ql)
    f = h + lam * q
    if flag == 'F2':
        ms = minors(mat([h, q, t * h, t * q, J(f)], 6), 5)
    else:
        ms = minors(mat([h, q, t * sp.diff(f, t)], 5), 3)
    out = []
    for m in ms:
        P = sp.Poly(sp.expand(m), lam)
        assert P.degree() <= 1
        out.append((sp.expand(P.coeff_monomial(1)), sp.expand(P.coeff_monomial(lam))))
    return out


def main():
    os.makedirs('data', exist_ok=True)
    op = json.load(open(ROOT + '/openings.json'))
    charts = [int(x) for x in sys.argv[1:]] or list(range(10))
    for i in charts:
        rows, hl, ql, g = chart(i)
        if i in EXC:
            # exceptional chart: a is a root of cond; reduce modulo cond (exact in Q[a]/(cond))
            cond = EXC[i]['cond']
            red = lambda e: sp.expand(sp.rem(sp.expand(sp.together(e)), cond, a))
            hl = [red(x) for x in hl]; ql = [red(x) for x in ql]
        for flag in ('F2', 'F4'):
            AB = flag_coeffs(flag, hl, ql)
            if i in EXC:
                AB = [(red(A), red(B)) for A, B in AB]
            with open('data/chart%d_%s.txt' % (i, flag), 'w') as fh:
                for j, x in enumerate(hl, 1):
                    fh.write('h %d %s\n' % (j, wr(x)))
                for j, x in enumerate(ql, 1):
                    fh.write('q %d %s\n' % (j, wr(x)))
                for k, (A, B) in enumerate(AB):
                    fh.write('A %d %s\n' % (k, wr(A)))
                    fh.write('B %d %s\n' % (k, wr(B)))
                for s in op[i]['nonzero']:
                    fh.write('guard %s\n' % s)
                fh.write('guard %s\n' % wr(g))
                if i in EXC:
                    fh.write('cond %s\n' % wr(EXC[i]['cond']))
            print(i, flag, 'deg A,B:', [(sp.Poly(A, a, b).total_degree() if A != 0 else -1,
                                         sp.Poly(B, a, b).total_degree() if B != 0 else -1) for A, B in AB][:4], flush=True)


if __name__ == '__main__':
    main()
