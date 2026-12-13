"""List of primes below 2^62 (descending from 2^62) whose product exceeds 2H, H from bounds.py (hex file),
plus a small margin; split into chunk files.  Usage: python3 mk_primes.py H_HEX_FILE NCHUNKS OUTPREFIX"""
import sys
def is_prime(n):   # deterministic Miller-Rabin for n < 3.3e24 (first 13 prime bases)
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
nch, pre = int(sys.argv[2]), sys.argv[3]
qs, prod, q = [], 1, 2 ** 62
while prod <= 2 * H:
    q -= 1
    if is_prime(q):
        qs.append(q); prod *= q
need = len(qs)
for _ in range(4):           # margin of 4 primes
    q -= 1
    while not is_prime(q): q -= 1
    qs.append(q)
print("primes needed: %d; written: %d (smallest %d)" % (need, len(qs), qs[-1]))
for i in range(nch):
    with open("%s%d.txt" % (pre, i), "w") as f:
        f.write("\n".join(str(x) for x in qs[i::nch]) + "\n")
