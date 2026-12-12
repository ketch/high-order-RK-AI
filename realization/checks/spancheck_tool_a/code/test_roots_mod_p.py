"""Check A: rings.roots_mod_p and is_probable_prime against brute force (small primes)."""
import os, random, sys
from fractions import Fraction
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'tools', 'spancheck'))
from rings import roots_mod_p, is_probable_prime
rnd = random.Random(7)
bad = 0
for P in [3, 5, 7, 11, 101, 1009]:
    for _ in range(200):
        d = rnd.randint(1, 8)
        co = [Fraction(rnd.randint(-20, 20), rnd.choice([1, 1, 2, 3])) for _ in range(d)] + [Fraction(rnd.choice([1, 2, -3]))]
        # force some repeated / many roots
        if rnd.random() < 0.3:
            rts = [rnd.randrange(P) for _ in range(d)]
            co = [Fraction(1)]
            for r in rts:
                co = [Fraction(0)] + co
                for i in range(len(co) - 1):
                    co[i] -= r * co[i + 1]
        if any(c.denominator % P == 0 for c in co) or co[-1].numerator % P == 0:
            continue
        ev = lambda x: sum((c.numerator * pow(c.denominator, -1, P)) * pow(x, k, P) for k, c in enumerate(co)) % P
        want = sorted(x for x in range(P) if ev(x) == 0)
        got = roots_mod_p(co, P)
        if got != want:
            bad += 1
            print('P=%d co=%s got %s want %s' % (P, co, got, want))
nb = sum(1 for n in range(2, 200000) if is_probable_prime(n) != all(n % q for q in range(2, int(n ** 0.5) + 1)))
print('roots_mod_p: %d mismatches; is_probable_prime mismatches below 2e5: %d' % (bad, nb))
for n in [3317044064679887385961981, 3825123056546413051, 318665857834031151167461]:  # strong pseudoprimes to many bases
    print(n, is_probable_prime(n))
