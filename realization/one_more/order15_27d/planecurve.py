"""Main a=2 component of fam.cpp (node of stage 6 = 2, node of stage 7 != 2): unit-scale v0 lie in the plane v2 = 3v4+8v5,
v3 = -3v4-6v5 [M]; fit the plane curve in (v1, v4, v5): forms of degree d vanishing on the points, RREF per prime.
usage: python3 planecurve.py DIR d p..."""
import sys, itertools
from endspaces import rref, nullspace
D, d = sys.argv[1], int(sys.argv[2])
mons = [m for m in itertools.product(range(d + 1), repeat=3) if sum(m) == d]
for p in map(int, sys.argv[3:]):
    pts = []
    for line in open('%s/fam_%d.txt' % (D, p)):
        a, b, c, dd, _, *v = line.split(); v = list(map(int, v))
        if a != '2' or b == '2' or not any(v): continue
        assert (v[1] - 3 * v[3] - 8 * v[4]) % p == 0 and (v[2] + 3 * v[3] + 6 * v[4]) % p == 0, line
        pts.append((v[0], v[3], v[4]))
    M = [[pow(x, m[0], p) * pow(y, m[1], p) * pow(z, m[2], p) % p for m in mons] for x, y, z in pts]
    N = nullspace(M, len(mons), p); R, _ = rref(N, p) if N else ([], 0)
    print(p, len(pts), 'monomials (v1,v4,v5) exps', mons if p == int(sys.argv[3]) else '', 'forms:', R)
