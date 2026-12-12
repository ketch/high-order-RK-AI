"""CRT reconstruction of the inverse-trace array with a common denominator built from ALL coefficients.

Our replacement for the `crt` step of ChatGPT's reconstruct.py (round 5), whose denominator is taken from 13
fixed indices; for the 54-sheet states all but one of those lie in H, and its run for Ib found nothing within
1,300 primes. Reads the cached residue vectors STATE-PRIME.npy (written by reconstruct.py --prime-range) for the
successive primes > 10^9, combines them incrementally, and at each checkpoint tries to reconstruct the whole
array: den = lcm of the denominators met while scanning every coefficient; z = den * value (symmetric residue).
Accepts only if max|z| * den < M / 2^65, and then checks z against den * (cached vector) modulo the next
NCHECK cached primes, none of which were used. Writes the same gzip text layout as reconstruct.py
(line 1: H, ascending; then one line per U_j), with mtime 0. A proposal only: exact.cpp must verify it.
usage: python3 crt_full.py CACHE STATE OUT.gz NMAX [FIRST_CHECKPOINT STEP NCHECK]
"""
import sys, math, gzip, time
if hasattr(sys, "set_int_max_str_digits"): sys.set_int_max_str_digits(0)
from pathlib import Path
import numpy as np
from sympy import nextprime
cache, state, out, nmax = Path(sys.argv[1]), sys.argv[2], Path(sys.argv[3]), int(sys.argv[4])
first, step, ncheck = (int(x) for x in (sys.argv[5:8] if len(sys.argv) > 7 else (600, 100, 10)))
sheets, dd, dn = {'Ia': (18, 439, 477), 'Ib': (54, 2409, 2501), 'IIa': (54, 2341, 2433)}[state]
p = 1000000000; primes = []
while True:
    p = int(nextprime(p))
    if not (cache / f'{state}-{p}.npy').exists(): break
    primes.append(p)
print('consecutive cached primes', len(primes), flush=True)
if len(primes) < min(nmax, first) + ncheck: raise SystemExit('not enough cached primes')
load = lambda q: np.load(cache / f'{state}-{q}.npy', allow_pickle=False)
def ratrec(a, M):
    r, s = M, a; v, u = 0, 1
    limit = math.isqrt(M // 2)
    while s > limit:
        q = r // s; r, s = s, r - q * s; v, u = u, v - q * u
    if u == 0 or abs(u) > limit or math.gcd(s, u) != 1: return None
    return abs(u)
def attempt(res, M):
    half = M // 2; den = 1; hden = None
    for j, a in enumerate(res):
        b = (a * den) % M
        if b > half: b -= M
        if 2 * b.bit_length() + 2 > M.bit_length():
            u = ratrec(b, M)
            if u is None: return None, f'coefficient {j} not reconstructible'
            den *= u
        if j == dd: hden = den.bit_length()
    z = [(a * den + half) % M - half for a in res]
    zb = max(abs(v).bit_length() for v in z)
    if zb + den.bit_length() > M.bit_length() - 65: return None, f'bound fails: z {zb} den {den.bit_length()} M {M.bit_length()}'
    return (z, den, zb, hden), 'ok'
res = None; M = 1; tic = time.time()
for k, p in enumerate(primes[:nmax], 1):
    v = load(p)
    if res is None: res = [0] * len(v)
    inv = pow(M, -1, p)
    res = [a + M * (((int(b) - a % p) * inv) % p) for a, b in zip(res, v.tolist())]
    M *= p
    if k >= first and (k - first) % step == 0:
        got, why = attempt(res, M)
        print('primes', k, 'modulus bits', M.bit_length(), why, round(time.time() - tic), 's', flush=True)
        if got is None: continue
        z, den, zb, hden = got
        g = 0
        for a in z: g = math.gcd(g, a)
        if g > 1: z = [a // g for a in z]
        bad = []
        for q in primes[k:k + ncheck]:
            w = load(q).tolist()
            # z = (den/g) * value; compare up to the common scalar den/g modulo q
            s = (den // g) % q if (den // g) % q else None
            if s is None or any((a - s * b) % q for a, b in zip(z, w)): bad.append(q)
        print('content removed bits', g.bit_length(), 'den bits', den.bit_length(), 'den bits after H', hden,
              'max |z| bits', max(abs(a).bit_length() for a in z), 'fresh-prime checks', ncheck, 'failed', bad, flush=True)
        if bad: continue
        with gzip.GzipFile(filename=str(out), mode='wb', mtime=0) as f:
            f.write((' '.join(map(str, z[:dd + 1])) + '\n').encode())
            for j in range(sheets):
                off = dd + 1 + j * (dn + 1); f.write((' '.join(map(str, z[off:off + dn + 1])) + '\n').encode())
        print('[proposal] written', out, 'primes used', k, flush=True)
        break
else:
    raise SystemExit('no reconstruction')
