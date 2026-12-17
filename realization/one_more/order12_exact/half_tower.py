"""Branch v8 = 1/2, exact: K = Q[v6]/(h12) (h12 the degree-12 factor of the core resultant).  Over K: gcd of F4, F5
in a; then E2 (in v9) and E3 (in v10) over K(a), with their discriminants tested for squares."""
import pickle, flint, sys
from fractions import Fraction as Fr
from half_flint import *
import fields
from fields import NF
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
h12 = [h for h, m in fl if h.degrees()[0] == 12][0]
co = [0]*13
for mon, cf in h12.terms(): co[int(mon[0])] = cf
NF.m = flint.fmpq_poly(co)
print('h12 =', NF.m)
th = NF.gen()
def to_univ(f, var):
    """f in Q[v6, ...] with only v6 and variable index var: list of NF coefficients in that variable"""
    deg = int(f.degrees()[var]); out = [NF.const(0) for _ in range(deg+1)]
    for mon, cf in f.terms():
        assert all(int(mon[i]) == 0 for i in range(5) if i not in (0, var)), 'unexpected variable'
        out[int(mon[var])] = out[int(mon[var])]+NF.const(Fr(int(cf.p), int(cf.q)))*th**int(mon[0])
    return out
def ptrim(p):
    while len(p) > 1 and p[-1] == 0: p = p[:-1]
    return p
def pmod(f, g):
    f = list(f); g = ptrim(g)
    while len(ptrim(f)) >= len(g) and not (len(ptrim(f)) == 1 and f[0] == 0):
        f = ptrim(f); q = f[-1]/g[-1]; k = len(f)-len(g)
        for i in range(len(g)): f[k+i] = f[k+i]-q*g[i]
        f = f[:-1] if f[-1] == 0 else f
        if not f: return [NF.const(0)]
    return ptrim(f) if f else [NF.const(0)]
def pgcd(f, g):
    f, g = ptrim(f), ptrim(g)
    while not (len(g) == 1 and g[0] == 0):
        f, g = g, pmod(f, g)
    return f
G = pgcd(to_univ(F4, 2), to_univ(F5, 2))
print('gcd of F4, F5 in a over K: degree', len(G)-1)
aK = -G[0]/G[1]
print('a in K: a =', aK.v)
# E2 main factor (degrees (5, 2, 5) in v6, v9, a) -> quadratic in v9 over K
E2m, rem2 = strip(B['E2'], [2])
while all(int(m[2]) > 0 for m in E2m.monoms()): E2m = E2m/a
def eval_va(f, var):
    """substitute v6 = th, a = aK; return coefficient list in variable var (NF)"""
    deg = int(f.degrees()[var]); out = [NF.const(0) for _ in range(deg+1)]
    for mon, cf in f.terms():
        assert all(int(mon[i]) == 0 for i in range(5) if i not in (0, 2, var))
        out[int(mon[var])] = out[int(mon[var])]+NF.const(Fr(int(cf.p), int(cf.q)))*th**int(mon[0])*aK**int(mon[2])
    return out
q9 = ptrim(eval_va(E2m, 1)); print('E2 over K: degree in v9 =', len(q9)-1)
def is_square_in_K(delta):
    """delta in K = Q[th]/(h12): square iff Res_th(h12(th), x^2 - delta(th)) splits as N(x - g) N(x + g)"""
    c2 = flint.fmpq_mpoly_ctx.get(('T', 'x'), 'lex'); T, x = c2.gens()
    hm = sum((c2.from_dict({(i, 0): c}) for i, c in enumerate(NF.m.coeffs())), c2.from_dict({}))
    dm = sum((c2.from_dict({(i, 0): c}) for i, c in enumerate(delta.v.coeffs())), c2.from_dict({}))
    res = hm.resultant(x**2-dm, 'T')
    cc, fl = res.factor()
    return [(int(h.degrees()[1]), m) for h, m in fl]
disc9 = q9[1]*q9[1]-4*q9[2]*q9[0]
print('disc of the v9-quadratic: factor degrees of Res(h12, x^2 - disc):', is_square_in_K(disc9))
