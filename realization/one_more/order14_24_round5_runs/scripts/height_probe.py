"""Estimate how many primes the CRT reconstruction of an inverse-trace array needs.

Reads the cached residue vectors (written by ChatGPT's reconstruct.py, file names STATE-PRIME.npy) for the
successive primes > 10^9 in order, CRTs a sample of coefficient indices, and reports, per index, the first
prime count from which the rational reconstruction (same algorithm as reconstruct.py) is stable through the
last available prime, with the numerator and denominator bit lengths. Read-only; heuristic [H].
usage: python3 height_probe.py CACHE STATE NPRIMES [NSAMPLE]
"""
import sys, math, random
from pathlib import Path
import numpy as np
from sympy import nextprime
cache, state, nmax = Path(sys.argv[1]), sys.argv[2], int(sys.argv[3])
nsample = int(sys.argv[4]) if len(sys.argv) > 4 else 200
def reconstruct(a, M):
    r, s = M, a; v, u = 0, 1
    limit = math.isqrt(M // 2)
    while s > limit:
        q = r // s; r, s = s, r - q * s; v, u = u, v - q * u
    if u == 0 or abs(u) > limit or math.gcd(s, u) != 1: return None
    return (s * (1 if u > 0 else -1), abs(u))
p = 1000000000; primes = []
for k in range(nmax):
    p = int(nextprime(p))
    f = cache / f'{state}-{p}.npy'
    if not f.exists(): break
    primes.append(p)
print('consecutive cached primes', len(primes))
first = np.load(cache / f'{state}-{primes[0]}.npy')
n = len(first); random.seed(131)
idx = sorted(set([0, 1, n - 1, n - 2] + random.sample(range(n), min(nsample, n))))
res = [0] * len(idx); M = 1; hist = {j: [] for j in idx}
for k, p in enumerate(primes, 1):
    v = np.load(cache / f'{state}-{p}.npy')
    inv = pow(M, -1, p)
    res = [a + M * (((int(v[j]) - a % p) * inv) % p) for a, j in zip(res, idx)]
    M *= p
    if k % 10 == 0:
        for a, j in zip(res, idx): hist[j].append((k, reconstruct(a, M)))
need = []
for j in idx:
    h = hist[j]; last = h[-1][1]; k0 = None
    if last is not None:
        for k, r in reversed(h):
            if r != last: break
            k0 = k
    need.append((k0, j, None if last is None else (abs(last[0]).bit_length(), last[1].bit_length())))
done = [t for t in need if t[0] is not None and t[0] < len(primes) - 20]
print('sampled indices', len(idx), 'stable before the last 20 primes', len(done))
for t in sorted(need, key=lambda t: (t[0] is None, t[0] or 0))[-15:]: print('index', t[1], 'stable from', t[0], 'bits (num, den)', t[2])
if done:
    dens = [t[2][1] for t in done]; nums = [t[2][0] for t in done]
    print('max den bits', max(dens), 'max num bits', max(nums), 'max stable-from', max(t[0] for t in done))
