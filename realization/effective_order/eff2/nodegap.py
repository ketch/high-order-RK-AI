import sys, mpmath as mp
sys.path.insert(0, ".")
import eob
mp.mp.dps = 40
for path in sys.argv[1:]:
    A, b, _ = eob.read_method(path, 40)
    c = [mp.fsum(r) for r in A]; s = len(c)
    gaps = sorted((abs(c[i]-c[j]), i+1, j+1) for i in range(s) for j in range(i+1, s))
    print(path.split("/")[-1], "c =", [mp.nstr(x, 6) for x in c], "min node gap %s (stages %d,%d)" % (mp.nstr(gaps[0][0], 3), gaps[0][1], gaps[0][2]), "min |b| %s" % mp.nstr(min(abs(x) for x in b), 3), flush=True)
