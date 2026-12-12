import sys
from mpmath import mp, mpf, nstr
mp.dps = 150
def rd(f):
    d = {}
    for l in open(f):
        t = l.split()
        if not t or t[0].startswith("#"): continue
        d[tuple(t[:-1])] = mpf(t[-1])
    return d
a, b = rd(sys.argv[1]), rd(sys.argv[2]); ks = set(a) | set(b)
only = [k for k in ks if (k in a) != (k in b)]
rel = max(abs(a.get(k, 0) - b.get(k, 0)) / max(abs(a.get(k, 0)), abs(b.get(k, 0))) for k in ks)
ab = max(abs(a.get(k, 0) - b.get(k, 0)) for k in ks); big = max(abs(v) for v in b.values())
print("entries only in one file:", len(only), "largest |value| there", nstr(max([abs(a.get(k, 0) - b.get(k, 0)) for k in only] + [0]), 3))
print("largest relative entry difference", nstr(rel, 3), "; largest absolute", nstr(ab, 3), "; largest |entry|", nstr(big, 3))
