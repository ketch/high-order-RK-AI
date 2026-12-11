"""Compare my systems (genb.py) with the author's msolve inputs, as sets of polynomials up to nonzero scalars mod p.

Usage: python3 cmpb.py DIR SUFFIX_STYLE [names...]
  style 'old': DIR/lin_p7_s6_{FT_Rij|b0_Ri6|FFr_Ri6|TFr_Ri6}_65521.ms  (author of realization/rkn, ~/rk_rkn/ms)
  style 'new': DIR/{NAME}_{prime}.ms for primes 65521, 1073741789, 2147483629 (gen7.py, ~/rk_rkn_o7/ms)
Also checks that each author file has no parentheses, declares the prime on line 2, and has coefficients in [0, p).
Also writes my own inputs for msolve (option --write OUTDIR PRIME names...).
"""
import os
import re
import sys
import sympy as sp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import genb


def options(name):
    kind, i, j = name[0], int(name[1]), int(name[2])
    if kind == 'E':
        return f'bhat0,rho0,c6=1,R{i}{j}' if j < 6 else f'bhat0,rho0,c6=1,c{i}=1'
    if kind == 'G':
        return f'bhat0,R{i}6'
    if kind == 'F':
        return f'bhat0,R{i}6,FF,ROWS'
    if kind == 'T':
        return f'bhat0,c1=0,R{i}6,TF,ROWS'
    raise ValueError(name)


def old_file(name):
    kind, i, j = name[0], name[1], name[2]
    tag = {'E': 'FT', 'G': 'b0', 'F': 'FFr', 'T': 'TFr'}[kind]
    return f'lin_p7_s6_{tag}_R{i}{j}_65521.ms'


def my_modp(name, prime):
    eqs, vs = genb.system(7, 6, options(name))
    out = set()
    for e in eqs:
        P = genb.to_int_poly(e, vs)
        d = {}
        for mon, cf in P.terms():
            cm = int(cf) % prime
            if cm:
                d[tuple(zip([v.name for v in vs], mon))] = cm
        if d:
            out.add(normalize(d, prime))
    return out, [v.name for v in vs], len(eqs)


def normalize(d, prime):
    # canonical monomial key: sorted tuple of (var, exp) with exp > 0
    dd = {}
    for mon, cf in d.items():
        key = tuple(sorted((v, e) for v, e in mon if e > 0))
        dd[key] = (dd.get(key, 0) + cf) % prime
    dd = {k: v for k, v in dd.items() if v}
    lead = max(dd)
    inv = pow(dd[lead], prime - 2, prime)
    return tuple(sorted((k, v * inv % prime) for k, v in dd.items()))


def parse_ms(path):
    txt = open(path).read()
    lines = txt.split('\n')
    vars_ = lines[0].strip().split(',')
    prime = int(lines[1].strip())
    body = ''.join(lines[2:]).replace(' ', '')
    assert '(' not in body and ')' not in body, path
    polys = [x for x in body.split(',') if x]
    out = set()
    maxc = 0
    for ptxt in polys:
        d = {}
        for term in re.findall(r'[+-]?[^+-]+', ptxt):
            sign = -1 if term.startswith('-') else 1
            term = term.lstrip('+-')
            cf = sign
            mon = {}
            for f in term.split('*'):
                if re.fullmatch(r'\d+', f):
                    cf *= int(f)
                    maxc = max(maxc, int(f))
                else:
                    v, k = (f.split('^') + ['1'])[:2]
                    assert v in vars_, (v, path)
                    mon[v] = mon.get(v, 0) + int(k)
            key = tuple(sorted(mon.items()))
            d[key] = (d.get(key, 0) + cf) % prime
        d = {k: v for k, v in d.items() if v}
        if d:
            out.add(normalize(d, prime))
    return out, vars_, prime, len(polys), maxc


def compare(name, path):
    A, avars, prime, npoly, maxc = parse_ms(path)
    M, mvars, neq = my_modp(name, prime)
    ok = (A == M) and set(avars) == set(mvars)
    print(f'{name} {os.path.basename(path)}: p={prime} author {npoly} polys ({len(A)} distinct up to scalar), '
          f'max coef {maxc} {"< p" if maxc < prime else ">= p !"}; mine {neq} ({len(M)} distinct); '
          f'vars equal {set(avars) == set(mvars)} ({len(avars)}); SAME SET: {A == M}'
          + ('' if ok else f'  only author: {len(A - M)}, only mine: {len(M - A)}'))
    return ok


def write_ms(name, prime, path):
    eqs, vs = genb.system(7, 6, options(name))
    lines = []
    for e in eqs:
        P = genb.to_int_poly(e, vs)
        terms = []
        for mon, cf in P.terms():
            cm = int(cf) % prime
            if cm == 0:
                continue
            fac = [str(cm)] + [f'{v.name}^{k}' if k > 1 else v.name for v, k in zip(vs, mon) if k > 0]
            terms.append('*'.join(fac))
        if terms:
            lines.append('+'.join(terms))
    txt = ','.join(v.name for v in vs) + '\n' + str(prime) + '\n' + ',\n'.join(lines) + '\n'
    assert '(' not in txt and ')' not in txt
    with open(path, 'w') as f:
        f.write(txt)
    print('wrote', path, len(vs), 'vars', len(lines), 'polys')


if __name__ == '__main__':
    if sys.argv[1] == '--write':
        outdir, prime = sys.argv[2], int(sys.argv[3])
        for n in sys.argv[4:]:
            write_ms(n, prime, os.path.join(outdir, f'{n}_{prime}.ms'))
        sys.exit(0)
    d, style = sys.argv[1], sys.argv[2]
    names = sys.argv[3:]
    allok = True
    for n in names:
        if style == 'old':
            allok &= compare(n, os.path.join(d, old_file(n)))
        else:
            for pr in (65521, 1073741789, 2147483629):
                allok &= compare(n, os.path.join(d, f'{n}_{pr}.ms'))
    print('ALL SAME' if allok else 'DIFFERENCES FOUND')
