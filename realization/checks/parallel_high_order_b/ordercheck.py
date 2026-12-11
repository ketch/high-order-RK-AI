"""Order check of an exact rational tableau (check B, own code).

Mode 'crt': every rooted tree through order P, exactly over Q, by reduction modulo primes q < 2^26
with a proved height bound (see CHECK.md, Section 2):
  for |t| = k <= P, N_t = LA^(k-1) Lb (gamma(t) Phi(t) - 1) is an integer with
  |N_t| <= LA^(P-1) Lb (P! ceil(||b||_1) ceil(||A||_inf)^(P-1) + 1) =: Nmax,
  where LA, Lb = lcm of the denominators of A, b. q does not divide LA Lb, so N_t = 0 mod q iff
  gamma(t) Phi(t) = 1 mod q. If this holds for primes with product > Nmax, then N_t = 0.
Mode 'mod': the same test modulo a given number of primes only ([M]).
In both modes: the order-(P+1) trees are counted modulo the first prime, and the bushy tree of order
P+1 is evaluated exactly over Q (b . c^P = 1/(P+1)?).

usage: python3 ordercheck.py FILE P crt|mod [NPRIMES] [--no-p1]
"""
import sys
import time
import math
from fractions import Fraction
import numpy as np
import trees
from rkio import read_tableau


def lcm_den(xs):
    L = 1
    for x in xs:
        if x:
            L = L * x.denominator // math.gcd(L, x.denominator)
    return L


def ceil_frac(x):
    return -((-x.numerator) // x.denominator)


def primes_below(start, count_needed_fn):
    """Yield primes q < start (descending), deterministic Miller-Rabin for q < 2^32."""
    def is_prime(n):
        if n < 2:
            return False
        for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
            if n % p == 0:
                return n == p
        d, r = n - 1, 0
        while d % 2 == 0:
            d //= 2
            r += 1
        for a in (2, 3, 5, 7, 11, 13, 17):
            x = pow(a, d, n)
            if x in (1, n - 1):
                continue
            for _ in range(r - 1):
                x = x * x % n
                if x == n - 1:
                    break
            else:
                return False
        return True
    n = start - 1
    while True:
        if is_prime(n):
            yield n
        n -= 1


def main():
    f = sys.argv[1]
    P = int(sys.argv[2])
    mode = sys.argv[3]
    nmod = int(sys.argv[4]) if mode == 'mod' else None
    do_p1 = '--no-p1' not in sys.argv
    split_k, split_n = 0, 1
    for a in sys.argv:
        if a.startswith('--split='):
            split_k, split_n = map(int, a[8:].split('/'))
    t0 = time.time()
    A, b = read_tableau(f)
    s = len(b)
    print('file', f, 'stages', s, 'P', P, 'mode', mode, flush=True)
    LA = lcm_den([x for r in A for x in r])
    Lb = lcm_den(b)
    nA = max(sum(abs(x) for x in r) for r in A)
    nb = sum(abs(x) for x in b)
    Nmax = LA ** (P - 1) * Lb * (math.factorial(P) * ceil_frac(nb) * max(1, ceil_frac(nA)) ** (P - 1) + 1)
    need_bits = Nmax.bit_length() + 8
    print('bits(LA) %d bits(Lb) %d ||A||_inf %.3e ||b||_1 %.3e; bits(Nmax) %d' % (
        LA.bit_length(), Lb.bit_length(), float(nA), float(nb), Nmax.bit_length()), flush=True)
    # exact bushy tree of order P+1 over Q
    c = [sum(r, Fraction(0)) for r in A]
    bushy = sum((b[i] * c[i] ** P for i in range(s)), Fraction(0))
    print('exact over Q: b.c^%d - 1/%d = %s (nonzero: %s)' % (P, P + 1,
          '%.6e' % float(bushy - Fraction(1, P + 1)), bushy != Fraction(1, P + 1)), flush=True)
    T = trees.gen_trees(P + 1 if do_p1 else P)
    print('trees generated through order', P + 1 if do_p1 else P, 'total', T['end'][-1], '%.1fs' % (time.time() - t0), flush=True)
    LL = LA * Lb
    prod_bits = 0.0
    nq = 0
    if split_n > 1:
        # this job uses the eligible primes with index = split_k mod split_n; the jobs together cover
        # disjoint prime sets, each with product > Nmax^(1/split_n) * 2^8, so the union has product > Nmax * 2^8
        need_bits = Nmax.bit_length() / split_n + 8
        print('split %d/%d: this job needs %.0f bits' % (split_k, split_n, need_bits), flush=True)
        do_p1 = do_p1 and split_k == 0
    elig = -1
    for q in primes_below(1 << 26, None):
        if LL % q == 0:
            print('skip prime', q, '(divides a denominator)', flush=True)
            continue
        elig += 1
        if elig % split_n != split_k:
            continue
        first = (nq == 0)
        if first:
            first_q = q
        fails = trees.check_mod(A, b, T, P, q, count_order=(P + 1 if (first and do_p1) else None))
        nq += 1
        prod_bits += math.log2(q)
        if any(fails[1:P + 1]):
            print('FAIL modulo', q, 'fails by order', fails, flush=True)
            print('RESULT: order conditions through', P, 'VIOLATED (nonzero mod q implies nonzero over Q)')
            sys.exit(1)
        if first:
            print('first prime', q, 'fails by order (1..%d):' % len(fails[1:]), fails[1:], '%.1fs' % (time.time() - t0), flush=True)
        if nq % 100 == 0:
            print('primes %d bits %.0f / %d  %.0fs' % (nq, prod_bits, need_bits, time.time() - t0), flush=True)
        if mode == 'mod' and nq >= nmod:
            print('RESULT [M]: all %d trees through order %d hold modulo %d primes (largest %d); %.0fs' % (
                T['end'][P], P, nq, (1 << 26), time.time() - t0))
            return
        if mode == 'crt' and prod_bits > need_bits:
            if split_n > 1:
                print('RESULT PART %d/%d: all %d trees through order %d hold modulo %d primes (eligible index = %d mod %d), product %.0f bits > %.0f bits; first %d last %d; %.0fs' % (
                    split_k, split_n, T['end'][P], P, nq, split_k, split_n, prod_bits, need_bits, first_q, q, time.time() - t0))
            else:
                print('RESULT [X via CRT]: all %d trees through order %d hold exactly over Q; %d primes, product %.0f bits > bits(Nmax)+1 = %d; %.0fs' % (
                    T['end'][P], P, nq, prod_bits, need_bits, time.time() - t0))
            return


if __name__ == '__main__':
    main()
