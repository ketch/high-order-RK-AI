"""My tableaux (310 digits, second.py) against the authors' text files: absolute and relative errors of the printed decimals; which entries are printed as 0. usage: compare.py MINE.txt AUTHORS.txt"""
import sys
from mpmath import mp, mpf
mp.dps = 330
def rd(f): return {tuple(l.split()[:-1]): (mpf(l.split()[-1]), l.split()[-1]) for l in open(f) if l[0] in 'ab'}
m, a = rd(sys.argv[1]), rd(sys.argv[2]); assert m.keys() == a.keys()
d = {k: abs(m[k][0]-a[k][0]) for k in m}; nz = [k for k in m if a[k][1] != '0']; ze = [k for k in m if a[k][1] == '0']
print('   %d numbers; largest absolute difference %s; largest relative difference of the %d nonzero entries %s; %d entries printed as 0, mine there: at most %s; smallest nonzero entry %s' % (len(m), mp.nstr(max(d.values()), 3), len(nz), mp.nstr(max(d[k]/abs(m[k][0]) for k in nz), 3), len(ze), mp.nstr(max([abs(m[k][0]) for k in ze] or [mpf(0)]), 3), mp.nstr(min(abs(m[k][0]) for k in nz), 3)))
