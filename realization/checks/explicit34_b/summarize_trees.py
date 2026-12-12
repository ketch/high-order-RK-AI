"""Summary of treetest.jl logs: python3 summarize_trees.py ORDER LOG...  (largest defects through ORDER, and at ORDER+1)"""
import sys
P = int(sys.argv[1])
for fn in sys.argv[2:]:
    rows = [l.split() for l in open(fn) if l.split() and l.split()[0].isdigit()]
    lo = [r for r in rows if int(r[0]) <= P]; hi = [r for r in rows if int(r[0]) == P + 1]
    ntree = sum(2 + int(r[5]) for r in lo)
    rel = max(max(float(r[1]), float(r[3]), float(r[6])) for r in lo); sc = max(max(float(r[2]), float(r[4]), float(r[7])) for r in lo)
    relr = max(float(r[6]) for r in lo); scr = max(float(r[7]) for r in lo)
    h = hi[0] if hi else None
    print("%s: %d trees through order %d: largest relative %.1e, scaled %.1e (random trees only: %.1e, %.1e)" % (fn, ntree, P, rel, sc, relr, scr), end="")
    if h: print("; order %d (bush / tall / largest random): relative %.1e / %.1e / %.1e, scaled %.1e / %.1e / %.1e" % (P + 1, float(h[1]), float(h[3]), float(h[6]), float(h[2]), float(h[4]), float(h[7])))
    else: print()
