"""The middle system (see NOTES.md) with flint multivariate polynomials over Q in v6, v8, a, v10, d.
Functionals are scaled to be polynomial: nu9 -> Gd*nu9 (gam = Gn/Gd), phi3 -> Gd*phi3.
Returns E2, E3 (main factors), the three join equations pair(w, JF) (w = q^2, s q^2, 30 J q^2), lam_k = pair(s^k, JF)
(k = 2..5), and the factors removed as spurious."""
import flint
from fractions import Fraction
from math import factorial
LEG = [(-1)**(6+k)*factorial(6+k)//(factorial(k)**2*factorial(6-k))*k for k in range(1, 7)]
ctx = flint.fmpq_mpoly_ctx.get(('v6', 'v8', 'a', 'v10', 'd'), 'degrevlex')
v6, v8, a, v10, d = ctx.gens()
one = ctx.from_dict({(0, 0, 0, 0, 0): 1}); zero = one-one
def C(x): x = Fraction(x); return one*flint.fmpq(x.numerator, x.denominator)
# polynomials in tau: lists of mpolys (index = power)
def padd(f, g):
    n = max(len(f), len(g)); return [(f[i] if i < len(f) else zero)+(g[i] if i < len(g) else zero) for i in range(n)]
def pscale(c, f): return [c*x for x in f]
def pmul(f, g):
    r = [zero]*(len(f)+len(g)-1)
    for i, x in enumerate(f):
        for j, y in enumerate(g): r[i+j] = r[i+j]+x*y
    return r
def peval(f, x):
    r = zero
    for c in reversed(f): r = r*x+c
    return r
def pder(f): return [k*f[k] for k in range(1, len(f))] or [zero]
def D1(f, x): return peval(pder(f), x)
def D2(f, x): return peval(pder(pder(f)), x)
T = [zero, one]
def tshift(f, x): return pmul([-x, one], f)          # (tau - x) f
def build():
    Dh = lambda v: v**3*(6*v**2-15*v+10)
    DH6 = Dh(v6); DH8 = Dh(v8)-30*(v8-v6)*v8**2*(v8-1)**2
    Gn = (v6 - 1)**3*(v6 - v8)*(v8 - 1)*(6*v6**2 - 15*v6 + 10); Gd = v8*(6*v6**2*v8 - 6*v6**2 - 15*v6*v8 + 14*v6 + 11*v8 - 10)
    nu9 = lambda f: Gd*(D1(f, v6)-DH6*D1(f, one))+Gn*D1(f, zero)
    phi0 = lambda f: D1(f, zero)
    phi2 = lambda f: D1(f, v8)-DH8*D1(f, one)
    phi3 = lambda f: Gd*(D2(f, v6)-DH6*D2(f, one))+Gn*D2(f, zero)
    # (tL)'(x) and Lt(tau) = (tL)(a tau)
    P = [C(LEG[k]*(k+1)) for k in range(6)]                 # (tL)' = sum (k+1) LEG[k] t^k
    E2 = Gd*(peval(P, a*v6)-DH6*peval(P, a))+Gn*peval(P, zero)
    Lt = [zero]+[C(LEG[k])*a**(k+1) for k in range(6)]
    # V8 basis: N, tau N, l (Lagrange, times its denominator)
    N = pmul(pmul([zero, one], [-one, one]), pmul([-v6, one], [-v8, one]))
    def lag(x, y, z, den):   # tau (tau-y)(tau-z) * den / (x (x-y)(x-z)), den divisible
        return pmul([zero, one], pmul([-y, one], [-z, one])), x*(x-y)*(x-z)
    # common denominator: 1*(1-v6)*(1-v8) * v6*(v6-1)*(v6-v8) * v8*(v8-1)*(v8-v6)
    p1, d1 = lag(one, v6, v8, None); p2, d2 = lag(v6, one, v8, None); p3, d3 = lag(v8, one, v6, None)
    l = padd(padd(pscale(d2*d3, p1), pscale(DH6*d1*d3, p2)), pscale(DH8*d1*d2, p3))
    e = [nu9(f) for f in (N, pmul(T, N), l)]
    f1 = padd(pscale(e[2], N), pscale(-e[0], l)); f2 = padd(pscale(e[2], pmul(T, N)), pscale(-e[1], l))
    rows = [[fn(tshift(f, v10)) for fn in (phi0, phi2, phi3)] for f in (f1, f2)]
    last = [phi0(Lt), phi2(Lt), phi3(Lt)]
    M = rows+[last]
    E3 = (M[0][0]*(M[1][1]*M[2][2]-M[1][2]*M[2][1])-M[0][1]*(M[1][0]*M[2][2]-M[1][2]*M[2][0])+M[0][2]*(M[1][0]*M[2][1]-M[1][1]*M[2][0]))
    Dl = rows[0][0]*rows[1][1]-rows[0][1]*rows[1][0]
    m0 = -(rows[0][2]*rows[1][1]-rows[0][1]*rows[1][2]); m2 = -(rows[0][0]*rows[1][2]-rows[0][2]*rows[1][0])
    nu10 = lambda f: m0*phi0(f)+m2*phi2(f)+Dl*phi3(f)
    f5 = padd(pscale(nu10(f2), f1), pscale(-nu10(f1), f2))
    return dict(E2=E2, E3=E3, f5=f5, Dl=Dl, e=e, Gd=Gd, Gn=Gn)
def strip(f, keep):
    """keep the factors of f that involve any variable in keep; return (main, removed factors)"""
    c, fl = f.factor(); main = one; rem = []
    for g, m in fl:
        if any(g.degrees()[i] > 0 for i in keep): main = main*g**m
        else: rem.append(g)
    return main, rem
