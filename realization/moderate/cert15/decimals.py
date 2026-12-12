"""Writes the midpoints of the enclosures as decimals (layout 'a i j value', 'b i value'). python3 -B decimals.py enclosures.txt out.txt (enclosures.txt (removed 2026-12-12; see realization/cleanup/METHODS.md)) [digits]"""
import sys
from fractions import Fraction
D = int(sys.argv[3]) if len(sys.argv) > 3 else 100; out = open(sys.argv[2], 'x'); out.write('# explicit Runge-Kutta method, 30 stages, classical order 15; an exact method with real algebraic coefficients is proved to exist\n# within 1e-%d of these numbers (absolute error of every coefficient; NOTES.md in this directory)\n# layout: a i j value, b i value (1-based)\n' % (D - 1))
for l in open(sys.argv[1]):
    if l[0] == '#': continue
    w = l.split(); m, r = int(w[-2]), int(w[-1]); n = (2 * abs(m) * 10 ** D + (1 << 400)) >> 401; assert abs(Fraction(n, 10 ** D) - Fraction(abs(m), 1 << 400)) + Fraction(r, 1 << 400) < Fraction(1, 10 ** (D - 1)); s = str(n).rjust(D + 1, '0')
    out.write(' '.join(w[:-2]) + ' ' + ('-' if m < 0 else '') + s[:-D] + '.' + s[-D:] + '\n')
