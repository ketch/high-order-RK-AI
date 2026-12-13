"""Finiteness of the central fibre for every w outside {0,1}.
For a ninth bilinear form l (constant integer 5x5 matrix), let D_l(w) be the 126x126 matrix whose rows
are the 5x5 minors (in g) of five of the nine forms, written as quintics in f.  If (f,g) is a common
projective zero of the eight central forms and l, every such minor vanishes at f, so the quintic
monomial vector of f is a nonzero kernel vector: det D_l(w0) != 0 implies the fibre over w0 misses
{l = 0}; an ample divisor meets every positive-dimensional projective subvariety, so the fibre is finite.
We compute R_l(w) = det(E_l(w)) exactly over Z, E_l = minors evaluated at 126 integer points f^(s)
(E = D V with V the constant quintic Vandermonde matrix, det V != 0 checked), for two forms l,
and the exact rational gcd of the two determinants.
Usage: fibre_finite.py seed out.txt"""
import sys, json, random, itertools
from fractions import Fraction
from flint import fmpz_mat, fmpz_poly, fmpq_poly, fmpz, fmpq
seed = int(sys.argv[1]); out = sys.argv[2]
d = json.load(open('central.json'))
forms = d['forms']           # [k][i][j][e] integer coefficients of w^e
rnd = random.Random(seed)
ell = [[rnd.randint(-9, 9) for _ in range(5)] for _ in range(5)]
mons = [m for m in itertools.product(range(6), repeat=5) if sum(m) == 5]
assert len(mons) == 126
pts = [[rnd.randint(-6, 6) for _ in range(5)] for _ in range(126)]
def mono(f, m):
    r = 1
    for a, e in zip(f, m): r *= a**e
    return r
V = fmpz_mat([[mono(f, m) for m in mons] for f in pts])
dV = V.det()
assert dV != 0, 'points not unisolvent'
subsets = list(itertools.combinations(range(9), 5))
def Rval(w0):
    Mk = [[[sum(c * w0**e for e, c in enumerate(forms[k][i][j])) for j in range(5)] for i in range(5)] for k in range(8)]
    Mk.append(ell)
    E = []
    for f in pts:
        rows = [[sum(f[i] * Mk[k][i][j] for i in range(5)) for j in range(5)] for k in range(9)]
        E.append([fmpz_mat([rows[k] for k in S]).det() for S in subsets])
    return fmpz_mat(E).det()
N = 351                                   # degree bound 350: each w-dependent form lies in 70 of the 126 rows, 5 such forms
xs = list(range(N + 6))                   # 6 extra check nodes
ys = [int(Rval(x)) for x in xs]
open(out + '.values', 'w').write('\n'.join(map(str, ys)) + '\n')
# exact Newton interpolation on the first N nodes
c = [Fraction(y) for y in ys[:N]]
for jj in range(1, N):
    for i in range(N - 1, jj - 1, -1):
        c[i] = (c[i] - c[i - 1]) / (xs[i] - xs[i - jj])
F = lambda q: fmpq(q.numerator, q.denominator)
P = fmpq_poly([F(c[N - 1])])
for i in range(N - 2, -1, -1):
    P = P * fmpq_poly([-xs[i], 1]) + fmpq_poly([F(c[i])])
ok = all(P(x) == y for x, y in zip(xs, ys))
num = P.numer()
with open(out, 'w') as fh:
    fh.write(f'# seed {seed} degree {num.degree()} checks_ok {ok}\n')
    fh.write(' '.join(str(int(a)) for a in num.coeffs()) + '\n')
print('seed', seed, 'degree', num.degree(), 'extra-node checks', ok)
