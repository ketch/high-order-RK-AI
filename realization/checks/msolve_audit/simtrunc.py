#!/usr/bin/env python3
"""simtrunc.py IN.ms OUT.ms : replace each integer coefficient c (|c| >= 2^31) by the signed 32-bit truncation
(c mod 2^32 mapped to [-2^31, 2^31)), to simulate the msolve 0.11.0 misreading described in CLAUDE.md. Prints count changed."""
import sys, re
EXP = re.compile(r'\^\s*\d+')
src = open(sys.argv[1]).read().split('\n', 2)
head = src[0] + '\n' + src[1] + '\n'
body = src[2]
n = 0
def tr(c):
    t = c % 2**32
    return t - 2**32 if t >= 2**31 else t
def fix_poly(p):
    global n
    # split into signed terms, keep exponents untouched
    out = []
    for m in re.finditer(r'([+-]?)([^+-]+)', p.replace(' ', '')):
        sign, term = m.group(1), m.group(2)
        # exponents may contain no signs here (only ^digits)
        facs = term.split('*')
        new = []
        mult = 1; others = []
        for f in facs:
            if f.isdigit(): mult *= int(f)
            else: others.append(f)
        if mult != 1 or not others:
            c = mult if sign != '-' else -mult
            if abs(c) >= 2**31:
                c2 = tr(c); n += 1
            else: c2 = c
            out.append('%+d' % c2 + (''.join('*' + f for f in others)))
        else:
            out.append(sign + term)
    s = ''.join(out)
    return s[1:] if s.startswith('+') else s
polys = body.split(',')
res = ','.join(fix_poly(p.strip()) if p.strip() else p for p in polys)
open(sys.argv[2], 'w').write(head + res + '\n')
print('changed', n)
