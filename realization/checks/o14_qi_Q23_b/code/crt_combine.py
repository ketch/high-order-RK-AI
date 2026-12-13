"""Combine the resmod ucprimes logs: every q is prime (deterministic Miller-Rabin, bases up to 41, valid
below 3.3e24), q < 2^62, all distinct, u_c mod q has degree <= 7396 (and = 7396), and the exact product of
the q exceeds 2H (H from bounds.py, hex).  Then every coefficient of c^k, k > 7396, of u_c is an integer of
absolute value <= H divisible by prod q > 2H, hence 0.
Usage: python3 crt_combine.py H_HEX_FILE LOG [LOG ...]"""
import sys, re, math

def is_prime(n):
    if n < 2: return False
    B = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41)
    for p in B:
        if n % p == 0: return n == p
    d, s = n - 1, 0
    while d % 2 == 0: d //= 2; s += 1
    for a in B:
        x = pow(a, d, n)
        if x in (1, n - 1): continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1: break
        else: return False
    return True

H = int(open(sys.argv[1]).read().strip(), 16)
res = {}
done = 0
for path in sys.argv[2:]:
    txt = open(path).read()
    done += txt.count("DONE")
    for m in re.finditer(r"^q (\d+) deg (-?\d+) c7396 (\d+)", txt, re.M):
        q, d = int(m.group(1)), int(m.group(2))
        assert q not in res, "repeated prime %d" % q
        res[q] = d
prod = 1
for q in res: prod *= q
print("logs: %d, finished: %d" % (len(sys.argv) - 2, done))
print("primes: %d distinct; all prime: %s; all < 2^62: %s" % (len(res), all(is_prime(q) for q in res), all(q < 2 ** 62 for q in res)))
print("degrees of u_c mod q: %s" % sorted(set(res.values())))
print("bit length of prod q: %d; of 2H: %d; prod q > 2H: %s" % (prod.bit_length(), (2 * H).bit_length(), prod > 2 * H))
ok = all(is_prime(q) for q in res) and all(d <= 7396 for d in res.values()) and prod > 2 * H
print("CONCLUSION: deg_c u_c <= 7396 over Z: %s" % ok)
