"""Galois orbits of the P4 candidate planes (not needed for the exclusion, which works without factoring).

  python3 norms.py polys.pkl       (polys.pkl from: p4run.py exact none polys.pkl)
For each case (A': w, B1: mu, B2: nu) the parameter polynomial P(x) over L = Q(y)(Y) is turned into a
polynomial in (y, Y, x) over Z and its norm N(x) = Res_y(q4(y), Res_Y(K(Y)/Y, P(y, Y, x))) is computed and
factored over Q.  The squarefree part of P is used (B2: the gcd of the minors has a double factor of degree 2)."""
import sys, pickle
from fractions import Fraction
from math import lcm
import flint
from flint import fmpz_poly, fmpq

ctx = flint.fmpz_mpoly_ctx.get(('y', 'Y', 'x'), 'lex'); y, Y, x = ctx.gens()
q4 = 8 * y**4 - 48 * y**3 + 109 * y**2 - 105 * y + 35
KC = [1, -27, 225, -825, 1485, -1287, 429]
Kt = sum(c * Y**i for i, c in enumerate(KC))
D = pickle.load(open(sys.argv[1], 'rb'))
for case, P in D.items():
    # P: list over powers of x of elements of L = tuples (powers of Y) of coefficient lists (powers of y)
    terms = []
    for i, el in enumerate(P):
        for j, cs in enumerate(el):
            if cs is None: continue
            for k, c in enumerate(cs): terms.append((Fraction(c), k, j, i))
    den = lcm(*[t[0].denominator for t in terms])
    F = sum(int(t[0] * den) * y**t[1] * Y**t[2] * x**t[3] for t in terms if t[0] != 0)
    R1 = Kt.resultant(F, 'Y'); N = q4.resultant(R1, 'y')
    co = [0] * (N.degrees()[2] + 1)
    for e, c in zip(N.monoms(), N.coeffs()): assert e[0] == 0 and e[1] == 0; co[e[2]] = int(c)
    Nx = fmpz_poly(co)
    sf = Nx.factor_squarefree()
    fac = Nx.factor()
    print(case, 'deg_x P =', len(P) - 1, '| norm degree', Nx.degree(),
          '| factorization over Q (degree^multiplicity):', ' '.join('%d^%d' % (g.degree(), m) for g, m in fac[1]), flush=True)
print('done')
