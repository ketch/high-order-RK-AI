"""Statements of order8/PROOF.md on existing methods reduced modulo a large prime, their reflections, all their peelings (index m > 0), and padded data with A eta != C eta, (m+1)bA != bY.
Coefficient tables come from ../lib.py (checked here by evaluating all conditions); everything else is own code.   Run: python3 -B methods.py"""
import os, sys
sys.path.insert(0, '..')
from own import *
import lib
from fractions import Fraction
from sympy import prevprime
P0 = 2**61 - 1
def conv(P, A, b): f = lambda x: (x.numerator*pow(x.denominator, -1, P) if isinstance(x, Fraction) else int(x)) % P; return [[f(x) for x in r] for r in A], [f(x) for x in b]
def get(nm):
    if nm == '(6,7)': return (P0,) + conv(P0, *lib.butcher67()) + (6,)
    if nm == '(8,11)':
        P = P0
        while True:
            P = prevprime(P)
            if P % 4 == 3 and pow(21, (P - 1)//2, P) == 1: break
        r = pow(21, (P + 1)//4, P); return (P,) + conv(P, *lib.cooper_verner(r, lambda n, d: n*pow(d, -1, P) % P)) + (8,)
    P, A, b = lib.stepanov_mod('../../../data/stepanov15_order10.txt'); return (P,) + conv(P, A, b) + (10,)
def integ(F, f, g, m):
    """<(1-t)^m f(1-t) g(t)>, f in powers of x = 1-t: i! (m+j)!/(m+i+j+1)!"""
    return sum(a*b*factorial(i)*factorial(m + j)*F.inv(factorial(m + i + j + 1)) for j, a in enumerate(f) for i, b in enumerate(g)) % F.P
def cut(D, R, q):
    """v in T_{q-1}, x in E_{q-1} with the smallest supports, and (2), (3) where lengths and supports allow"""
    F, s, P, m = D.F, D.s, D.F.P, D.m; nx, xr = D.low(q - 1); nv, vr = R.low(q - 1); x, g = xr[:s], xr[s:]; v, om = vr[:s][::-1], vr[s:]; last = s - nv
    fac = F.inv(factorial(m)); Ig = integ(F, om, g, m)*fac % P; Jg = D.lA(xr)[s:]; IJ = integ(F, om, Jg, m)*fac % P; tg = integ(F, om, [0] + g[:-1], m)*fac % P
    assert Ig == D.dot(v, x) and IJ == D.dot(v, D.Av(x)) and tg == D.dot(v, [a*b for a, b in zip(D.c, x)])
    M, T = D.mom(v, q), None; tc = all((M[k + 1] - D.c[last - 1]*M[k]) % P == 0 for k in range(q - 1))
    print(f'  q={q}: v in T_{q-1} on 1..{last}, x in E_{q-1} on {nx+1}..{s}; <om g>=0: {Ig==0}, <t om g>=0: {tg==0}, <om Jg>=0: {IJ==0}; moments of v zero: {[int(a==0) for a in M]}, geometric: {tc}; '
          f'c_{last-1}=c_{last}: {D.c[last-2]==D.c[last-1]}; dim of rows on 2..{last-1} killing F_{q-1}: {len(D.rows(q-1,last-1))}')
    return v, x
if __name__ == '__main__':
    for nm in ('(6,7)', '(8,11)', '(10,15)'):
        P, A, b, p = get(nm); F = Field(P); s = len(A); D = Datum(F, A, [sum(r) for r in A], [1]*s, b, 0, p); m = 0; print(nm)
        bad = D.violations(p); assert not any(bad[:p]) and bad[p]
        while p >= 4:
            R = D.reflect(); i1, h = check_lemmas(D, f'order {p}, index {m}, point', p); i2, h1 = check_lemmas(R, f'order {p}, index {m}, rows ', p); s = D.s
            for k in range(p):                                                  # F'_k kills E_{p-1-k}, T_k kills F_{p-1-k}
                assert all(D.dot(u[::-1], y[:s]) == 0 for u in R.Fk[k] for y in D.S[p-1-k]) and all(D.dot(u[:s][::-1], y) == 0 for u in R.S[k] for y in D.Fk[p-1-k])
            assert s >= (3*(p//2) - 1 if p % 2 == 0 and p >= 8 else p)
            if p % 2 == 0 and not h1: cut(D, R, p//2)
            # padded data: an extra first stage with node 5, eta = 1, b = 0 and an extra last stage with eta = 0, b = 1, node 7, uncoupled: conditions unchanged, both first relations fail
            A2 = [[0]*(s + 2)] + [[0] + r + [0] for r in D.A] + [[0]*(s + 2)]; D2 = Datum(F, A2, [5] + D.c + [7], [1] + D.eta + [0], [0] + D.b + [1], m, p); assert not any(D2.violations(p - 1))
            for X in (D2, D2.reflect()):
                assert X.f[1] == 1 and all(X.f[k] >= k for k in range(1, p - 1))
            # peel: b -> bA, delete the last stage
            b2 = [sum(D.b[i]*D.A[i][j] for i in range(s)) % P for j in range(s)]; assert b2[-1] == 0; m += 1; p -= 1
            D = Datum(F, [r[:-1] for r in D.A[:-1]], D.c[:-1], D.eta[:-1], b2[:-1], m, p); assert not any(D.violations(p - 1))
    print('OK')
