"""b1_gb_crt.py OUT : Chinese remaindering and rational reconstruction of the whole reduced Groebner
basis of homog(I') (degrevlex, variables Y,c,b,h) from gbp/G_<p>.txt.  All files must have the same
supports (checked).  The reconstruction from all primes must agree with the one from all but the
last 25 primes (checked), else the program stops.  Writes OUT in Singular syntax.  A
reconstruction: b1_gb_verify.sing proves the result is the Groebner basis."""
import glob, re, math, sys
from fractions import Fraction
files = sorted(glob.glob('gbp/G_*.txt'))
term = re.compile(r'([+-]?)(\d*)((?:[Ycbh]\d*)*)')
def parse_file(fn):
    out = []
    for s in open(fn).read().replace('\n', '').split(','):
        d = []
        for sg, co, mono in term.findall(s):
            if not co and not mono:
                continue
            c = int(co) if co else 1
            d.append((mono, -c if sg == '-' else c))
        out.append(d)
    return out
def ratrec(a, m):
    bound = math.isqrt(m//2)
    r0, r1, s0, s1 = m, a % m, 0, 1
    while r1 > bound:
        q = r0//r1; r0, r1 = r1, r0 - q*r1; s0, s1 = s1, s0 - q*s1
    if s1 == 0 or abs(s1) > bound:
        return None
    return Fraction(r1, s1)
mons = None; vals = None; M = 1; Mhalf = None; snap = None
for k, fn in enumerate(files, 1):
    p = int(fn.split('_')[-1][:-4])
    G = parse_file(fn)
    if mons is None:
        mons = [[m for m, c in d] for d in G]
        vals = [c % p for d in G for m, c in d]; M = p
    else:
        assert [[m for m, c in d] for d in G] == mons, 'supports differ at %d' % p
        cs = [c for d in G for m, c in d]
        inv = pow(M % p, -1, p)
        vals = [v + M*(((c - v)*inv) % p) for v, c in zip(vals, cs)]
        M *= p
    if k == len(files) - 25:
        snap = (list(vals), M)
    if k % 50 == 0:
        print(k, 'primes read', flush=True)
print('primes', len(files), 'bits', M.bit_length(), 'coefficients', len(vals), flush=True)
rec = [ratrec(v, M) for v in vals]
assert all(r is not None for r in rec), 'not all reconstructed'
rec0 = [ratrec(v, snap[1]) for v in snap[0]]
assert rec0 == rec, 'reconstruction not stable over the last 25 primes'
print('stable over the last 25 primes; max digits', max(len(str(abs(r.numerator))) + len(str(r.denominator)) for r in rec), flush=True)
def monostr(m):
    return '*'.join(v + ('^' + e if e else '') for v, e in re.findall(r'([Ycbh])(\d*)', m)) or '1'
it = iter(rec)
with open(sys.argv[1], 'w') as fh:
    polys = []
    for ms in mons:
        terms = []
        for m in ms:
            r = next(it)
            terms.append('(%s)*%s' % (str(r), monostr(m)))
        polys.append('+'.join(terms))
    fh.write(',\n'.join(polys) + '\n')
print('written', flush=True)
