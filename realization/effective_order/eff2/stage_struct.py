import sys, mpmath as mp
from rightside import read_method
mp.mp.dps = 40
for path in sys.argv[1:]:
    A, b = read_method(path); s = len(b)
    c = [mp.fsum(r) for r in A]
    Ac = [mp.fsum(A[i][j]*c[j] for j in range(s)) for i in range(s)]
    Ac2 = [mp.fsum(A[i][j]*c[j]**2 for j in range(s)) for i in range(s)]
    q = [Ac[i]-c[i]**2/2 for i in range(s)]
    q3 = [Ac2[i]-c[i]**3/3 for i in range(s)]
    Aq = [mp.fsum(A[i][j]*q[j] for j in range(s)) for i in range(s)]
    f = lambda v: " ".join("%9s" % mp.nstr(x, 2) for x in v)
    print(path); print(" c ", f(c)); print(" b ", f(b)); print(" q ", f(q)); print(" q3", f(q3)); print(" Aq", f(Aq))
