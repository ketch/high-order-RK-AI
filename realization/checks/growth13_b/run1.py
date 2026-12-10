import sys, time
from count_b import make, ALL
t0 = time.time()
claimed = {(2,2):8, (2,3):13, (2,4):18, (2,5):23, (3,2):21, (3,3):28, (3,4):35, (4,2):36, (4,3):46, (5,2):55}
for complete in (False, True):
  for l4 in ('notes', 'strong'):
    f = make(ALL, l4=l4, complete=complete)
    r = {gh: f(*gh) for gh in claimed}
    print('all six rules, L4 =', l4, 'complete =', complete, ':', r)
    print('   differences from the NOTES:', {gh: (r[gh], claimed[gh]) for gh in claimed if r[gh] != claimed[gh]})
print('time %.1f s' % (time.time()-t0))
