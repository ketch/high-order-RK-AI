# Checker B: distinct-degree factorization of F mod p (degrees of the residue fields of the Galois orbits of F at p).
import sys, time
import numpy as np
sys.path.insert(0, "code")
from ring import AF, poly_gcd_np, trim
from place import load_F

def divexact(a, b, p):
    a = trim(np.array(a, dtype=np.int64) % p); b = trim(np.array(b, dtype=np.int64) % p)
    q = np.zeros(max(len(a) - len(b) + 1, 1), dtype=np.int64)
    ib = pow(int(b[-1]), p - 2, p)
    while len(a) >= len(b) and len(a):
        cf = int(a[-1]) * ib % p
        sh = len(a) - len(b)
        q[sh] = cf
        a[sh:] = (a[sh:] - cf * b) % p
        a = trim(a)
    assert len(a) == 0
    return q

Fc = load_F(sys.argv[1]); p = int(sys.argv[2])
t0 = time.time()
R = AF(p, Fc)
X = R.gen()
Frem = R.F.copy()
h = X
degs = []
i = 0
while len(trim(Frem)) - 1 > 0:
    i += 1
    if 2 * i > len(trim(Frem)) - 1:
        degs.append((len(trim(Frem)) - 1, 1)); break
    h = h ** p
    g = poly_gcd_np(Frem, (h - X).v, p)
    dg = len(g) - 1
    if dg > 0:
        assert dg % i == 0
        degs.append((i, dg // i))
        Frem = divexact(Frem, g, p)
print(f"p = {p}: F mod p has irreducible factors of degrees (degree, count): {degs}; total {sum(a*b for a,b in degs)}  ({time.time()-t0:.1f} s)")
