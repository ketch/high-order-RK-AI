"""control.py FILE OUT: copy of a method with the coefficient a_20,15 changed by 1e-40 (negative control for the tree test)"""
import sys
from mpmath import mp, mpf
mp.dps = 130; out = open(sys.argv[2], 'x'); n = 0
for l in open(sys.argv[1]):
    if l.startswith('a 20 15 '): l = 'a 20 15 '+mp.nstr(mpf(l.split()[3])+mpf(10)**-40, 120)+'\n'; n += 1
    out.write(l)
assert n == 1
