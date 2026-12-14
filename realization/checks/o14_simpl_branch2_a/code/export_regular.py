#!/usr/bin/env python3
"""Read the regular chart (curve C(k,x), shape v_1..v_5, nonzero guards) from ChatGPT's data file
cgpt/order14-24/interior/end_checks/remaining.json (data only; no ChatGPT code is run) and write it as
plain coefficient lists:  one block per polynomial, header '# name', then lines 'i j num den' meaning
(num/den) k^i x^j.  Variables in the file: a = k, b = x.

Usage: python3 export_regular.py remaining.json out.txt
"""
import json
import re
import sys
from fractions import Fraction

TERM = re.compile(r'^([+-]?)\s*(\d+(?:/\d+)?)?\s*\*?\s*((?:[ab](?:\^\d+)?\*?)*)$')


def parse_poly(s):
    s = s.replace(' ', '')
    assert '(' not in s and ')' not in s, 'expanded polynomials only'
    # split at + or - that are not at the start
    parts = re.split(r'(?=[+-])', s)
    poly = {}
    for p in parts:
        if not p:
            continue
        sign = -1 if p[0] == '-' else 1
        if p[0] in '+-':
            p = p[1:]
        factors = p.split('*')
        coef = Fraction(1)
        i = j = 0
        for f in factors:
            if f.startswith('a'):
                i += int(f[2:]) if '^' in f else 1
            elif f.startswith('b'):
                j += int(f[2:]) if '^' in f else 1
            else:
                coef *= Fraction(f)
        key = (i, j)
        poly[key] = poly.get(key, 0) + sign * coef
    return {k: v for k, v in poly.items() if v != 0}


def evalp(P, a, b):
    return sum(c * a ** i * b ** j for (i, j), c in P.items())


def main(src, out):
    d = json.load(open(src))['regular']
    polys = [('C', d['curve'])] + [(f'v{i+1}', d['shape'][i]) for i in range(5)] + \
            [(f'guard{i}', g) for i, g in enumerate(d['nonzero'])]
    with open(out, 'x') as fh:
        for name, s in polys:
            P = parse_poly(s)
            # sanity: re-evaluate the string at a random rational point with Python's own evaluator
            a, b = Fraction(3, 7), Fraction(-5, 11)
            expr = re.sub(r'(\d+)/(\d+)', r'F(\1,\2)', s.replace('^', '**'))
            expr = re.sub(r'(?<![\w(,])(\d+)(?![\d,)])', r'F(\1)', expr)
            val = eval(expr, {'__builtins__': {}}, {'F': Fraction, 'a': a, 'b': b})
            assert evalp(P, a, b) == val, name
            fh.write(f'# {name} {len(P)}\n')
            for (i, j), c in sorted(P.items()):
                fh.write(f'{i} {j} {c.numerator} {c.denominator}\n')
            degk = max(i for i, j in P)
            degx = max(j for i, j in P)
            print(name, 'terms', len(P), 'bidegree', (degk, degx),
                  'max denominator', max(c.denominator for c in P.values()))


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2])
