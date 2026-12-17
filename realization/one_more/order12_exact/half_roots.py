"""Branch v8 = 1/2: numerical roots of each factor of the core resultant, the common roots a of F4, F5, and a check
against the real middle solutions with x8 = a/2 listed in ../order12_opt/NOTES.md Section 3."""
import pickle, flint, mpmath as mp
from half_flint import *
mp.mp.dps = 50
D = pickle.load(open('half_core.pkl', 'rb'))
B = build()
cs = B['f5'][1:]; g = cs[0]
for c in cs[1:]: g = g.gcd(c)
cs = [c/g for c in cs]
from math import factorial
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
R = F4.resultant(F5, 'a'); c0, fl = R.factor()
def uni(h, var):   # univariate coefficient list (in v6) of an mpoly in v6 only
    deg = h.degrees()[0]; co = [0]*(deg+1)
    for mon, cf in h.terms(): co[int(mon[0])] = mp.mpf(int(cf.p))/int(cf.q)
    return co
def coeffs_in_a(f, v6val):
    """f(v6val, a) as a list of mp coefficients in a"""
    deg = f.degrees()[2]; co = [mp.mpf(0)]*(deg+1)
    for mon, cf in f.terms(): co[int(mon[2])] += mp.mpf(int(cf.p))/int(cf.q)*v6val**int(mon[0])
    return co
print('known real solutions with x8 = a/2 (v6 = x6/a, a):', [(0.071407/0.647195, 0.647195), (0.180834/1.035807, 1.035807), (0.076167/0.500174, 0.500174)])
for h, m in fl:
    co = uni(h, 0)
    if len(co) <= 2: print('factor', h, 'mult', m, '(spurious: v6 = 0)'); continue
    rts = mp.polyroots(co[::-1], maxsteps=500, extraprec=500)
    print('factor of degree %d, multiplicity %d:' % (len(co)-1, m))
    for r in rts:
        p4 = coeffs_in_a(F4, r); p5 = coeffs_in_a(F5, r)
        ra = mp.polyroots(p4[::-1], maxsteps=500, extraprec=500)
        common = [x for x in ra if abs(mp.polyval(p5[::-1], x)) < mp.mpf(10)**-20*max(1, max(abs(c) for c in p5))]
        print('   v6 = %s   common a: %s' % (mp.nstr(r, 12), [mp.nstr(x, 12) for x in common]))
