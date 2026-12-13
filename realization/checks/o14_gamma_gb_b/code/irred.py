"""Irreducibility of R over Q by factorization patterns modulo primes (a second route, besides fmpz_poly.factor
in gbplace.py and Singular's factorize in irred.sing).

    python3 irred.py ELIMFILE

R is primitive (content 1).  If R = A B over Z with 0 < deg A < 66, then modulo every prime p not dividing the
leading coefficient and the discriminant, deg A is a sum of degrees of a subset of the irreducible factors of R
mod p.  The script intersects these sets of subset sums over primes until only {0, 66} remains."""
import sys
from flint import fmpz_poly, nmod_poly
from gbplace import read_poly_k

E = read_poly_k(sys.argv[1])
R = fmpz_poly(E)
n = R.degree()
assert R.content() == 1
possible = set(range(n + 1))
p = 1000
used = 0
from sympy import nextprime
while possible != {0, n}:
    p = nextprime(p)
    Rp = nmod_poly([c % p for c in E], p)
    if Rp.degree() < n or Rp.gcd(Rp.derivative()).degree() > 0:
        continue                                  # p divides the leading coefficient or the discriminant
    degs = [f.degree() for f, m in Rp.factor()[1] for _ in range(m)]
    sums = {0}
    for d in degs:
        sums |= {s + d for s in sums}
    possible &= sums
    used += 1
    print('p', p, 'factor degrees', sorted(degs), 'possible degrees of a factor left:', len(possible) - 2)
print('R irreducible over Q: degree', n, 'primes used', used)
