"""Write the middle system (middle_flint.py) as an msolve input.
python3 gen_middle_flint.py OUT PRIME [ORDER]   ORDER: comma-separated variable order, default zz,v6,v8,a,v10,d
(--fix=VAR=VALUE: substitute a rational value (repeatable).)
(--light: saturate only by a, d, c5 (or lam2, lam3 with --elimd).)
(--elimd: eliminate d = 2 lam3/(3 lam2): equations 9 lam2 lam4 = 8 lam3^2, 27 lam2^2 lam5 = 20 lam3^3.)
(the last variable is the one msolve tries first as eliminating variable).  PRIME 0 = char 0 (integer coefficients).
Equations: E2, E3 (main factors), pair(q^2, JF), pair(s q^2, JF), pair(30 J q^2, JF) (F = a^5 f5(t/a), content of f5
removed), zz * a * d * c5 * lam2 * (all removed factors) - 1 (lam2 = pair(s^2, JF): without it a
1-dim spurious set appears where pair(g, JF) = 0 for all g in s^2 P_3 and d is arbitrary), c5 = coefficient of tau^5 in f5."""
import sys, time, pickle
from fractions import Fraction
from math import factorial
from half_flint import *
T0 = time.time()
out, prime = sys.argv[1], int(sys.argv[2])
elimd = '--elimd' in sys.argv; light = '--light' in sys.argv
fixes = [x[6:] for x in sys.argv if x.startswith('--fix=')]
argv = [x for x in sys.argv if x not in ('--elimd', '--light') and not x.startswith('--fix=')]
order = (argv[3] if len(argv) > 3 else ('zz,v6,v9,a,v10' if elimd else 'zz,v6,v9,a,v10,d')).split(',')
B = build()
E2, rem2 = strip(B['E2'], [2]); E3, rem3 = strip(B['E3'], [3])
while E2.degrees()[2] > 0 and (E2 % a if False else None) is None and all(m[2] > 0 for m in E2.monoms()): E2 = E2/a      # remove the factor a
cs = B['f5'][1:]
g = cs[0]
for c in cs[1:]: g = g.gcd(c)
cs = [c/g for c in cs]
for c in cs: assert c*g == c*g
print('f5 content removed; degrees', [c.degrees() for c in cs], 'time %.1f' % (time.time()-T0), flush=True)
_, remg = g.factor()
remg = [h for h, m in remg]
fc = [zero]+[cs[k-1]*a**(5-k) for k in range(1, 6)]           # F = sum fc[k] t^k
JFc = [zero]+[fc[k]*Fraction(1, k+1) for k in range(len(fc))] if False else [zero]+[fc[k]*flint.fmpq(1, k+1) for k in range(len(fc))]
beta = lambda i, j: flint.fmpq(factorial(i)*factorial(j), factorial(i+j+1))
def pr(gc, coeffs):
    r = zero
    for i, gi in enumerate(gc):
        for j, fj in enumerate(coeffs): r = r+gi*fj*beta(i, j)
    return r
q = [zero, -d, one]; q2 = pmul(q, q); sq2 = [zero]+q2
w1 = [zero, zero, zero, 10*d**2, -15*d, 6*one]
M = [pr(w, JFc) for w in (q2, sq2, w1)]
lam = [pr([zero]*k+[one], JFc) for k in range(6)]
prod = a*d*cs[4]*lam[2]
if elimd:
    M = [9*lam[2]*lam[4]-8*lam[3]**2, 27*lam[2]**2*lam[5]-20*lam[3]**3]   # d = 2 lam3/(3 lam2)
    prod = a*cs[4]*lam[2]*lam[3]
spur = rem2+rem3+remg
seen = set()
for h in ([] if light else spur):
    key = str(h)
    if key in seen or h.is_constant(): continue
    seen.add(key); prod = prod*h
print('saturation factors:', len(seen), 'degree of product', prod.degrees(), flush=True)
pickle.dump(dict(E2=str(E2), E3=str(E3), M=[str(m) for m in M], lam=[str(x) for x in lam], spur=sorted(seen), c5=str(cs[4])), open(out+'.pkl', 'wb'))
names = ('v6', 'v9', 'a', 'v10', 'd')
if fixes:
    sub = {}
    for fx in fixes:
        k, v = fx.split('='); v = Fraction(v); sub[k] = flint.fmpq(v.numerator, v.denominator)
    E2, E3, M, prod = E2.subs(sub), E3.subs(sub), [m.subs(sub) for m in M], prod.subs(sub)
    order = [o for o in order if o not in sub]
def fmt(e, with_zz=False):
    """e: fmpq_mpoly in (v6,v8,a,v10,d), optionally times zz minus 1; integer coefficients"""
    terms = e.terms() if hasattr(e, 'terms') else None
    import math
    tl = list(e.terms())
    den = 1
    for mon, c in tl: den = den*int(c.q)//math.gcd(den, int(c.q))
    parts = []
    for mon, c in tl:
        ci = int(c.p)*(den//int(c.q))
        if prime: ci %= prime
        if ci == 0: continue
        ex = dict(zip(names, mon))
        if with_zz: ex['zz'] = 1
        m = '*'.join(('%s^%d' % (v, ex[v]) if ex[v] > 1 else v) for v in order if ex.get(v, 0))
        parts.append(str(ci) if not m else (m if ci == 1 else str(ci)+'*'+m))
    if with_zz:
        ci = (-den) % prime if prime else -den
        parts.append(str(ci))
    s = '+'.join(parts).replace('+-', '-')
    assert '(' not in s and ')' not in s
    return s
with open(out, 'w') as fo:
    fo.write(','.join(order)+'\n%d\n' % prime)
    fo.write(',\n'.join([fmt(E2), fmt(E3)]+[fmt(m) for m in M]+[fmt(prod, with_zz=True)])+'\n')
print('wrote', out, 'degrees E2', E2.degrees(), 'E3', E3.degrees(), 'M', [m.degrees() for m in M], 'time %.1f' % (time.time()-T0))
