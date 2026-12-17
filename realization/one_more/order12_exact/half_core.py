"""Branch v8 = 1/2: the pairing conditions involve only (v6, a).  Compute F4 = 9 lam2 lam4 - 8 lam3^2 and
F5 = 27 lam2^2 lam5 - 20 lam3^3 (lam_k = pair(s^k, JF), F = a^5 f5(t/a), content of f5 removed), their resultant in
a, and its factorization over Q [X]."""
import time, pickle, flint
from math import factorial
from half_flint import *
T0 = time.time()
B = build()
cs = B['f5'][1:]; g = cs[0]
for c in cs[1:]: g = g.gcd(c)
cs = [c/g for c in cs]
print('f5 / content: degrees', [c.degrees() for c in cs], flush=True)
fc = [zero]+[cs[k-1]*a**(5-k) for k in range(1, 6)]
JFc = [zero]+[fc[k]*flint.fmpq(1, k+1) for k in range(len(fc))]
beta = lambda i, j: flint.fmpq(factorial(i)*factorial(j), factorial(i+j+1))
def pr(gc, coeffs):
    r = zero
    for i, gi in enumerate(gc):
        for j, fj in enumerate(coeffs): r = r+gi*fj*beta(i, j)
    return r
lam = [pr([zero]*k+[one], JFc) for k in range(6)]
F4 = 9*lam[2]*lam[4]-8*lam[3]**2; F5 = 27*lam[2]**2*lam[5]-20*lam[3]**3
for nm, f in (('F4', F4), ('F5', F5)):
    c, fl = f.factor(); print(nm, 'factors:', [(h.degrees(), m) for h, m in fl], flush=True)
R = F4.resultant(F5, 'a')
c, fl = R.factor()
print('resultant in a: factors (degrees in v6, multiplicity):', [(h.degrees()[0], m) for h, m in fl], 'time %.1f' % (time.time()-T0))
pickle.dump(dict(cs=[str(x) for x in cs], F4=str(F4), F5=str(F5), lam=[str(x) for x in lam], res=[(str(h), m) for h, m in fl]), open('half_core.pkl', 'wb'))
for h, m in fl:
    print('  ', h if h.degrees()[0] <= 4 else '(degree %d)' % h.degrees()[0])
