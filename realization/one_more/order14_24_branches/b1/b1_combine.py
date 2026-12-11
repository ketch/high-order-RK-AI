"""b1_combine.py OUT : Chinese remaindering and rational reconstruction of the monic squarefree
b-eliminant from elim/m_<p>.txt (b1_msolve_worker.py).  Uses the primes whose degrees agree with
the majority.  Writes OUT (primitive integer coefficients, ascending) if the reconstruction from all
primes but the last two agrees with the reconstruction from all primes.  A reconstruction only;
see NOTES.md for what is proved about it."""
import sys, glob, math
from collections import Counter
from fractions import Fraction


def ratrec(a, m):
    bound = math.isqrt(m//2)
    r0, r1, s0, s1 = m, a % m, 0, 1
    while r1 > bound:
        q = r0//r1
        r0, r1 = r1, r0 - q*r1
        s0, s1 = s1, s0 - q*s1
    if s1 == 0 or abs(s1) > bound:
        return None
    return Fraction(r1, s1)


data = {}
for f in glob.glob('elim/m_*.txt'):
    p = int(f.split('_')[-1][:-4])
    head, co = open(f).read().splitlines()
    data[p] = (tuple(map(int, head.split())), list(map(int, co.split())))
mode = Counter(h for h, c in data.values()).most_common(1)[0][0]
use = sorted(p for p, (h, c) in data.items() if h == mode)
print('primes', len(data), 'used', len(use), 'degrees (sqfree, ideal, param):', mode,
      'discarded:', sorted(set(data) - set(use)))


def crt(ps):
    res, M = None, 1
    for p in ps:
        co = data[p][1]
        if res is None:
            res, M = co[:], p
        else:
            res = [x + M*(((y - x)*pow(M, -1, p)) % p) for x, y in zip(res, co)]; M *= p
    rec = [ratrec(x, M) for x in res]
    return rec, M


if len(use) < 3:
    sys.exit('too few primes')
r1, M1 = crt(use[:-2]); r2, M2 = crt(use)
okk = all(x is not None for x in r1) and r1 == r2
print('bits', M2.bit_length(), 'stable over the last two primes:', okk)
if okk:
    den = 1
    for x in r2:
        den = den*x.denominator//math.gcd(den, x.denominator)
    ints = [int(x*den) for x in r2]
    gg = 0
    for x in ints:
        gg = math.gcd(gg, x)
    ints = [x//gg for x in ints]
    open(sys.argv[1], 'w').write(' '.join(map(str, ints)) + '\n')
    print('written: degree', len(ints) - 1, 'max digits', max(len(str(abs(x))) for x in ints))
