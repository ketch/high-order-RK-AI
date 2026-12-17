"""RREF bases of the forms of degree d vanishing on the unit-scale v0 of a subfamily (curvefit.py), lifted to Q by CRT and
rational reconstruction; the last prime(s) given after '--' are used only as a check.  usage: python3 liftforms.py DIR SUB d p... -- pcheck..."""
import sys, itertools, math
from fractions import Fraction
from endspaces import rref, nullspace
from sympy.ntheory.modular import crt
D, sub, d = sys.argv[1], sys.argv[2], int(sys.argv[3]); a = sys.argv[4:]; k = a.index('--'); ps = list(map(int, a[:k])); pc = list(map(int, a[k + 1:]))
mons = [m for m in itertools.product(range(d + 1), repeat=5) if sum(m) == d]
def forms(p):
    pts = set()
    for line in open('%s/fam_%d.txt' % (D, p)):
        a_, b, c, dd, _, *v = line.split(); v = tuple(map(int, v))
        if sub == 'ab' and a_ != b: continue
        if sub == 'a2' and (a_ != '2' or b == '2'): continue
        if any(v): pts.add(v)
    M = [[math.prod(pow(x, e, p) for x, e in zip(v, m)) % p for m in mons] for v in pts]
    N = nullspace(M, len(mons), p); R, piv = rref(N, p) if N else ([], [])
    return R, piv
def ratrec(x, m):
    r0, r1 = m, x % m; s0, s1 = 0, 1; Bd = math.isqrt(m // 2)
    while r1 > Bd: q = r0 // r1; r0, r1 = r1, r0 - q * r1; s0, s1 = s1, s0 - q * s1
    return Fraction(r1, s1) if s1 and abs(s1) <= Bd else None
F = {p: forms(p) for p in ps + pc}
piv0 = F[ps[0]][1]; assert all(F[p][1] == piv0 for p in ps + pc), {p: F[p][1] for p in ps + pc}
M = math.prod(ps); lifted = []
for i in range(len(piv0)):
    row = [ratrec(int(crt(ps, [F[p][0][i][j] for p in ps])[0]), M) for j in range(len(mons))]
    lifted.append(row)
ok = all(all(x is not None for x in row) for row in lifted)
print('forms', len(piv0), 'lifted:', ok)
for p in pc:
    agree = all((row[j].numerator * pow(row[j].denominator, -1, p) - F[p][0][i][j]) % p == 0 for i, row in enumerate(lifted) for j in range(len(mons)))
    print('check prime', p, 'agrees:', agree)
import pickle; pickle.dump((mons, lifted), open('tmp/lift_%s_%d.pkl' % (sub, d), 'wb'))
for row in lifted: print(' + '.join('%s*%s' % (c, '*'.join('v%d^%d' % (i + 1, e) for i, e in enumerate(m) if e)) for c, m in zip(row, mons) if c))
