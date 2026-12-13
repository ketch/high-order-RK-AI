"""Convert data/chart{i}_{flag}.txt (and curve/candidate polynomials given as strings) to JSON term lists for the
Julia engine: each polynomial over Q in (a, b) is a list of [i, j, "num", "den"] for num/den * a^i b^j.
Usage: python3 e2_json.py            -> data/chart{i}_{flag}.json for all charts
"""
import json, os, sys
import sympy as sp

a, b = sp.symbols('a b')


def terms(e):
    e = sp.expand(sp.sympify(e.replace('^', '**')) if isinstance(e, str) else e)
    if e == 0:
        return []
    P = sp.Poly(e, a, b)
    out = []
    for (i, j), c in zip(P.monoms(), P.coeffs()):
        c = sp.Rational(c)
        out.append([i, j, str(c.p), str(c.q)])
    return out


def read(fn):
    d = {'h': {}, 'q': {}, 'A': {}, 'B': {}, 'guard': [], 'cond': None}
    for line in open(fn):
        key = line.split(' ', 1)[0]
        if key in ('h', 'q', 'A', 'B'):
            _, idx, s = line.split(' ', 2)
            d[key][int(idx)] = s.strip()
        elif key == 'guard':
            d['guard'].append(line.split(' ', 1)[1].strip())
        elif key == 'cond':
            d['cond'] = line.split(' ', 1)[1].strip()
    return d


def convert(i, flag):
    d = read('data/chart%d_%s.txt' % (i, flag))
    n = len(d['A'])
    out = {'chart': i, 'flag': flag,
           'h': [terms(d['h'][j]) for j in range(1, 6)],
           'q': [terms(d['q'][j]) for j in range(1, 6)],
           'A': [terms(d['A'][k]) for k in range(n)],
           'B': [terms(d['B'][k]) for k in range(n)],
           'guard': [terms(g) for g in d['guard']],
           'cond': terms(d['cond']) if d['cond'] else None}
    json.dump(out, open('data/chart%d_%s.json' % (i, flag), 'w'))


if __name__ == '__main__':
    for i in range(10):
        for flag in ('F2', 'F4'):
            convert(i, flag)
    print('ok')
