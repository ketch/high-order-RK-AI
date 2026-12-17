import sys, glob
from fractions import Fraction as F
def load(f):
    d = {}
    for l in open(f):
        w = l.split()
        if w and w[0] in "ab": d[tuple(w[:-1])] = F(w[-1])
    return d
A = {f: load(f) for f in sorted(glob.glob("dec2/exact_real_*.txt"))}
B = {f: load(f) for f in sorted(glob.glob("dec/s19_p12_c8half_real_*.txt"))}
for fa, da in A.items():
    best = min(((max(abs(da[k]-db[k]) for k in da), fb) for fb, db in B.items()), key=lambda x: x[0])
    print(fa, "closest numeric_method file", best[1], "max difference %.2e" % float(best[0]))
