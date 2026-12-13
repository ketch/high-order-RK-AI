"""Combine the u_c runs (uc_crt.jl primes ...): every prime q is checked prime (deterministic Miller-Rabin for
q < 2^64), all q distinct, all formal degrees attained mod q, u_c mod q of degree <= 7396, and
sum log2 q > log2 H + 1, with log2 H from uc_crt.jl bound.  Then every coefficient of c^k, k > 7396, of u_c
is 0 over Z (|coefficient| <= H, divisible by prod q > 2H).
Usage: python3 crt_check.py LOG_BOUND LOG1 [LOG2 ...]"""
import math, re, sys

def is_prime64(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2; s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True

log2H = float(re.search(r"log2 H <= ([0-9.]+)", open(sys.argv[1]).read()).group(1))
qs = {}
for path in sys.argv[2:]:
    for line in open(path):
        m = re.match(r"(\d+) (\d+) degrees_ok=(\w+) deg_c=(-?\d+) coeff7396=(\d+)", line)
        if m:
            i, q, ok, dc = int(m.group(1)), int(m.group(2)), m.group(3) == "true", int(m.group(4))
            assert q not in qs, "repeated prime"
            qs[q] = (ok, dc)
assert all(is_prime64(q) and q > 2**61 for q in qs), "not all primes > 2^61"
bad = [q for q, (ok, dc) in qs.items() if not ok or dc > 7396]
s = sum(math.log2(q) for q in qs)
print("primes: %d distinct, all prime and > 2^61; formal degrees attained and deg_c(u_c mod q) <= 7396 at all: %s"
      % (len(qs), not bad))
print("sum log2 q = %.1f, log2 H + 1 = %.1f: %s" % (s, log2H + 1, s > log2H + 1))
print("degrees mod q equal to 7396 at all primes: %s" % all(dc == 7396 for (_, dc) in qs.values()))
