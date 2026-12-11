"""typeN_bounds.py: least number of stages of a DIRK method of order p (linear problems) with an end of type N
(no origin row at that end), from the counts of ../../checks/dirk_lower2b/bounds2b.py (variant 'all', the one used for
FINDINGS 157/165 up to the K0 of lower3, which does not matter for p <= 22).  Run from this folder: python3 typeN_bounds.py"""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'checks', 'dirk_lower2b'))
import bounds2b as B
known = {12: 15, 13: 18, 14: 20, 15: 23, 16: 26, 17: 29, 18: 32, 19: 36, 20: 39, 21: 43, 22: 47}   # README, 2026-12-11
print(' p   OO  ON  NN | general  with an N end | best known | N end > best known?')
for p in range(12, 23):
    b, r = B.bound(p, 'all')
    nb = min(r[1], r[2])
    print('%2d  %3d %3d %3d | %7d  %13d | %10d | %s' % (p, *r, b, nb, known[p], 'yes' if nb > known[p] else 'no'))
