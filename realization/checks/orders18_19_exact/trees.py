"""Numerical test of all rooted trees by spans (ballc.trees, midpoints of the enclosures). python3 trees.py 18|19 [theta]: with theta the method of order 19 is built with theta1 + 1e-20."""
import sys, time
from build import *
p = int(sys.argv[1]); t0 = time.time(); q = lambda *a, **k: None; G, L, H, M = whole(p, q)
if len(sys.argv) > 2: M = join(p, G, L, right(G, G['th'].mid()+R('1e-20')), M['base']); print('control: theta changed by 1e-20')
D = b.trees(M['A'], M['b'], p, -450); print('order %d: largest defect for orders 1..%d %s, order %d %s; time %.1f s' % (p, p, b.small(b.biggest(D[:p])), p+1, b.small(D[p]), time.time()-t0))
