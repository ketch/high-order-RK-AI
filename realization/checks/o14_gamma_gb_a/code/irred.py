"""Irreducibility of R over Q by Rabin's test modulo 1000037 (no factoring routine used).
R has integer coefficients and degree 66; if its reduction modulo a prime has degree 66 and is irreducible,
R is irreducible over Q (Gauss's lemma: a factorization over Q gives one over Z, which reduces with the same
degrees).  Rabin: f of degree n is irreducible over F_p iff x^(p^n) = x mod f and gcd(x^(p^(n/r)) - x, f) = 1
for every prime r dividing n.  Usage: python3 irred.py R66.txt"""
import sys
from flint import fmpz_poly, nmod_poly, fmpz
R = fmpz_poly([int(x) for x in open(sys.argv[1])])
p = 1000037; n = 66
assert fmpz(p).is_prime() and R.degree() == n
f = nmod_poly([int(a) % p for a in R.coeffs()], p)
assert f.degree() == n
x = nmod_poly([0, 1], p)


def frob_iter(e):                          # x^(p^e) mod f
    y = x
    for _ in range(e):
        y = y.pow_mod(p, f)
    return y


assert frob_iter(n) == x
for r in (2, 3, 11):
    g = (frob_iter(n // r) - x).gcd(f)
    assert g.degree() == 0, r
print('Rabin test modulo', p, ': R is irreducible over F_p of degree 66, hence irreducible over Q')

# control: the same test must reject R modulo 1000039 (factor degrees 1, 3, 16, 46 there)
def rabin(fp, pp):
    xx = nmod_poly([0, 1], pp); y = xx
    pw = []
    for e in range(1, n + 1):
        y = y.pow_mod(pp, fp); pw.append(y)
    if pw[n - 1] != xx:
        return False
    return all((pw[n // r - 1] - xx).gcd(fp).degree() == 0 for r in (2, 3, 11))


assert rabin(f, p)
assert not rabin(nmod_poly([int(a) % 1000039 for a in R.coeffs()], 1000039), 1000039)
print('control: the test accepts R mod 1000037 and rejects R mod 1000039')
