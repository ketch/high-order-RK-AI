"""Independent reader for tableau files (check B).

Layout: lines 'a i j value' and 'b i value' (1-based), '#' comments. Values are read as exact
Fractions when they are integers or p/q; decimal strings are read as exact Fractions of the decimal
(so that |x| <= threshold tests can be done exactly as well).
Fails fast on anything unexpected.
"""
from fractions import Fraction
import re

_DEC = re.compile(r'^[+-]?(\d+\.?\d*|\.\d+)([eE][+-]?\d+)?$')


def parse_value(v):
    v = v.strip()
    if '/' in v:
        n, d = v.split('/')
        return Fraction(int(n), int(d))
    if re.fullmatch(r'[+-]?\d+', v):
        return Fraction(int(v))
    if _DEC.match(v):
        return Fraction(v)   # exact value of the decimal string
    # mpmath style like '1.23e-5' handled above; anything else is an error
    raise ValueError('cannot parse value %r' % v)


def read_tableau(path):
    A = {}
    b = {}
    s = 0
    with open(path) as f:
        for ln, line in enumerate(f, 1):
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            t = line.split()
            if t[0] == 'a':
                if len(t) != 4:
                    raise ValueError('%s:%d bad a line' % (path, ln))
                i, j = int(t[1]), int(t[2])
                if not (1 <= j < i):
                    raise ValueError('%s:%d not strictly lower: %d %d' % (path, ln, i, j))
                if (i, j) in A:
                    raise ValueError('%s:%d duplicate a %d %d' % (path, ln, i, j))
                A[(i, j)] = parse_value(t[3])
                s = max(s, i)
            elif t[0] == 'b':
                if len(t) != 3:
                    raise ValueError('%s:%d bad b line' % (path, ln))
                i = int(t[1])
                if i in b:
                    raise ValueError('%s:%d duplicate b %d' % (path, ln, i))
                b[i] = parse_value(t[2])
                s = max(s, i)
            else:
                raise ValueError('%s:%d unknown line %r' % (path, ln, line[:40]))
    Am = [[Fraction(0)] * s for _ in range(s)]
    for (i, j), v in A.items():
        Am[i - 1][j - 1] = v
    bv = [b.get(i, Fraction(0)) for i in range(1, s + 1)]
    return Am, bv
