"""b1_gb_bits.py : how many primes the reconstruction of the Groebner basis of homog(I') needs.
For the three longest basis elements (in the first file), Chinese remaindering and rational
reconstruction of all coefficients over the primes of gbp/, reporting when they stop changing."""
import glob, re, math
from fractions import Fraction
files = sorted(glob.glob('gbp/G_*.txt'))
def polys(fn):
    return open(fn).read().replace('\n', '').split(',')
first = polys(files[0])
idx = sorted(range(len(first)), key=lambda i: -len(first[i]))[:3]
term = re.compile(r'([+-]?)(\d*)((?:[Ycbh]\d*)*)')
def parse(s):
    d = {}
    for sg, co, mono in term.findall(s):
        if not co and not mono:
            continue
        c = int(co) if co else 1
        if sg == '-':
            c = -c
        d[mono] = c
    return d
def ratrec(a, m):
    bound = math.isqrt(m//2)
    r0, r1, s0, s1 = m, a % m, 0, 1
    while r1 > bound:
        q = r0//r1; r0, r1 = r1, r0 - q*r1; s0, s1 = s1, s0 - q*s1
    if s1 == 0 or abs(s1) > bound:
        return None
    return Fraction(r1, s1)
res = None; M = 1; last = None
for k, fn in enumerate(files, 1):
    p = int(fn.split('_')[-1][:-4])
    ps = polys(fn)
    cur = [parse(ps[i]) for i in idx]
    if res is None:
        res = [{m: c % p for m, c in d.items()} for d in cur]; M = p
    else:
        for r, d in zip(res, cur):
            assert set(r) == set(d), 'support differs at %d' % p
            for m in r:
                r[m] = r[m] + M*(((d[m] - r[m])*pow(M, -1, p)) % p)
        M *= p
    if k % 25 == 0:
        rec = [{m: ratrec(c, M) for m, c in r.items()} for r in res]
        ok = all(v is not None for r in rec for v in r.values())
        print(k, 'primes', M.bit_length(), 'bits', 'all reconstructed' if ok else 'not yet', 'same as before' if ok and rec == last else '', flush=True)
        last = rec if ok else None
