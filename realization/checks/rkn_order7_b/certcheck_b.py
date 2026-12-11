"""Check B: exact check of the certificates in realization/rkn/order7/certs/.

For a system NAME with generators f_1..f_m (in certs/NAME.sing) and cofactors m_1..m_m (in certs/*.cert):
 (1) every f_i equals a nonzero rational multiple of one of MY equations of the same system (genb.py, generated
     from the definitions with options bhat0,dropb,rho0,c6=1,Rij), and every one of my equations is a multiple of
     some f_i (so the two generating sets agree up to scalars);
 (2) sum_i m_i f_i == 1 identically over Q, computed with sympy's sparse polynomial ring over QQ (exact rationals);
 (3) negative control: changing one coefficient of one cofactor makes (2) fail.
Usage: python3 certcheck_b.py SING CERT OPTIONS
"""
import os
import re
import sys
import sympy as sp
from sympy.polys.rings import ring
from fractions import Fraction
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import genb


def parse_into(R, names, s):
    s = s.strip().replace('//', '/').replace(' ', '')
    assert '(' not in s and ')' not in s
    if s in ('', '0'):
        return R.zero
    idx = {n: k for k, n in enumerate(names)}
    terms = {}
    for tm in re.findall(r'[+-]?[^+-]+', s):
        sign = -1 if tm.startswith('-') else 1
        tm = tm.lstrip('+-')
        coef = Fraction(sign)
        e = [0] * len(names)
        for f in tm.split('*'):
            if re.fullmatch(r'\d+(/\d+)?', f):
                coef *= Fraction(f)
            else:
                v, k = (f.split('^') + ['1'])[:2]
                e[idx[v]] += int(k)
        e = tuple(e)
        terms[e] = terms.get(e, 0) + coef
    return R.from_dict({e: sp.QQ(c.numerator, c.denominator) for e, c in terms.items() if c != 0})


def read_sing(path):
    txt = open(path).read()
    m = re.search(r'ring R = 0, \(([^)]*)\)', txt)
    names = m.group(1).split(',')
    body = txt.split('ideal I =', 1)[1].strip().rstrip(';')
    polys = [x.strip() for x in body.split(',\n') if x.strip()]
    return names, polys


def monic(P):
    lc = P.LC
    return P.quo_ground(lc)


def main(sing, cert, opts):
    names, ftxt = read_sing(sing)
    R, *gens = ring(','.join(names), sp.QQ)
    F = [parse_into(R, names, x) for x in ftxt]
    # my system
    eqs, vs = genb.system(7, 6, opts)
    assert set(v.name for v in vs) <= set(names), (set(v.name for v in vs) - set(names))
    mine = [R.from_dict({tuple(dict(zip([v.name for v in vs], mon)).get(n, 0) for n in names): sp.QQ(cf.p, cf.q)
                         for mon, cf in sp.Poly(e, *vs, domain='QQ').terms()}) for e in eqs]
    Fm = set(monic(f) for f in F if f != 0)
    Mm = set(monic(g) for g in mine if g != 0)
    print(f'{os.path.basename(sing)}: {len(F)} generators in the certificate system, {len(mine)} of mine;'
          f' every f_i is a multiple of one of mine: {Fm <= Mm}; every one of mine is a multiple of some f_i: {Mm <= Fm}')
    lines = open(cert).read().strip().split('\n')
    cnames = lines[0].strip().split(',')
    assert set(cnames) == set(names), 'variable sets differ'
    cof = [parse_into(R, names, x) for x in lines[1:]]  # terms are read by variable name, in the ring's order
    print(f'{os.path.basename(cert)}: {len(cof)} cofactors, {sum(len(c) for c in cof)} terms, '
          f'max total degree {max(max((sum(m) for m in c.monoms()), default=0) for c in cof)}')
    assert len(cof) == len(F)
    S = R.zero
    for m_, f_ in zip(cof, F):
        S += m_ * f_
    ok = (S == R.one)
    print('sum m_i f_i == 1 over Q:', ok, '' if ok else f'(residual has {len(S)} terms)')
    # negative control
    k = max(range(len(cof)), key=lambda i: len(cof[i]))
    c2 = list(cof)
    mon = c2[k].monoms()[0]
    c2[k] = c2[k] + R.from_dict({mon: sp.QQ(1, 7)})
    S2 = R.zero
    for m_, f_ in zip(c2, F):
        S2 += m_ * f_
    print('negative control (one cofactor coefficient changed by 1/7): sum == 1:', S2 == R.one)
    return ok and Fm <= Mm and Mm <= Fm and S2 != R.one


if __name__ == '__main__':
    r = main(sys.argv[1], sys.argv[2], sys.argv[3])
    print('CERTIFICATE VALID' if r else 'CERTIFICATE CHECK FAILED')
