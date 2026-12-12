"""Tiny entries and node multisets (checker A). usage: python3 tiny_and_nodes.py FILE1 FILE2"""
import sys
from decimal import Decimal, getcontext
getcontext().prec = 400
def read(f):
    A, b = {}, {}
    for l in open(f):
        w = l.split()
        if not w or w[0].startswith('#'): continue
        if w[0] == 'a': A[(int(w[1]), int(w[2]))] = Decimal(w[3])
        else: b[int(w[1])] = Decimal(w[2])
    return A, b
cs = []
for f in sys.argv[1:3]:
    A, b = read(f); s = max(b)
    for thr in ('1e-60', '1e-100', '1e-200'):
        t = Decimal(thr)
        print(f, 'nonzero entries with |x| <', thr, ':', sum(1 for v in list(A.values()) + list(b.values()) if v != 0 and abs(v) < t))
    big = sorted(((abs(v), k) for k, v in A.items()), reverse=True)[:5]
    print('  largest |a|:', [('%.3e' % float(v), k) for v, k in big])
    # stages that become unused if entries below 1e-60 are set to zero
    used = set(j for (i, j), v in A.items() if abs(v) >= Decimal('1e-60')) | set(i for i, v in b.items() if abs(v) >= Decimal('1e-60'))
    print('  stages unused when entries below 1e-60 are zeroed:', sorted(set(range(1, s+1)) - used))
    c = [sum((A.get((i, j), Decimal(0)) for j in range(1, i)), Decimal(0)) for i in range(1, s+1)]
    cs.append(sorted(c))
    # repeated nodes
    groups = {}
    for i, x in enumerate(c, 1): groups.setdefault(round(float(x), 10), []).append(i)
    print('  repeated nodes (to 1e-10):', {k: v for k, v in groups.items() if len(v) > 1})
d = [abs(x - y) for x, y in zip(*cs)]
print('sorted node lists: max difference %.3e; count of differences > 1e-6: %d' % (float(max(d)), sum(1 for x in d if x > Decimal('1e-6'))))
