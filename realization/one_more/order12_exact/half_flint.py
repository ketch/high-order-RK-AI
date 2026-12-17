"""The middle system on the branch v8 = 1/2 (x8 = c_3 = a/2), where the stage-9 determinant (identities.py, factor
2 v8 - 1) vanishes for every v9, so v9 is a free unknown.  Flint polynomials over Q in v6, v9, a, v10, d.
nu9: the left kernel of the 6 x 6 matrix [J V8, (tau - v9) V8] (rank 5), as a row of 5 x 5 cofactors.
E2 = nu9(Lt); B5 = V8 cap ker nu9 = <f1, f2>; E3: [J f1, J f2, (tau - v10) f1, (tau - v10) f2, Lt] has rank <= 4
(one 5 x 5 minor; the five vectors lie in ker nu9); nu10: a kernel row of the 4 x 6 matrix [J f1, J f2, (tau-v10) f1,
(tau-v10) f2] that is independent of nu9 (cofactors after fixing the moment-6 coordinate to 0); f5, F, the pairings
as in middle_flint.py."""
import flint
from fractions import Fraction
from math import factorial
LEG = [(-1)**(6+k)*factorial(6+k)//(factorial(k)**2*factorial(6-k))*k for k in range(1, 7)]
ctx = flint.fmpq_mpoly_ctx.get(('v6', 'v9', 'a', 'v10', 'd'), 'degrevlex')
v6, v9, a, v10, d = ctx.gens()
one = ctx.from_dict({(0, 0, 0, 0, 0): 1}); zero = one-one
def C(x): x = Fraction(x); return one*flint.fmpq(x.numerator, x.denominator)
def padd(f, g):
    n = max(len(f), len(g)); return [(f[i] if i < len(f) else zero)+(g[i] if i < len(g) else zero) for i in range(n)]
def pscale(c, f): return [c*x for x in f]
def pmul(f, g):
    r = [zero]*(len(f)+len(g)-1)
    for i, x in enumerate(f):
        for j, y in enumerate(g): r[i+j] = r[i+j]+x*y
    return r
def J(f): return [zero]+[f[k]*flint.fmpq(1, k+1) for k in range(len(f))]
def coeffs16(f): return [(f[k] if k < len(f) else zero) for k in range(1, 7)]      # tau^1..tau^6
def det(M):
    n = len(M)
    if n == 1: return M[0][0]
    if n == 2: return M[0][0]*M[1][1]-M[0][1]*M[1][0]
    r = zero
    for j in range(n):
        if M[0][j] == zero: continue
        minor = [row[:j]+row[j+1:] for row in M[1:]]
        r = r+(-1)**j*M[0][j]*det(minor)
    return r
def left_kernel_row(M):
    """M: list of n-1 column vectors of length n (as lists), rank n-1: a row r with r . col = 0 for all columns,
    r_i = (-1)^i det(M without row i)"""
    n = len(M[0])
    return [(-1)**i*det([[col[k] for col in M] for k in range(n) if k != i]) for i in range(n)]
def app(nu, f):      # functional with moments nu[0..5] = nu(tau^1..tau^6) applied to a polynomial (list) without constant term
    c = coeffs16(f); r = zero
    for x, y in zip(nu, c): r = r+x*y
    return r
def build():
    V8_ = C(Fraction(1, 2))
    Dh = lambda v: v**3*(6*v**2-15*v+10)
    DH6 = Dh(v6); DH8 = C(Fraction(-7, 16))+C(Fraction(15, 8))*v6          # Dh(1/2) - 30 (1/2 - v6)/16
    N = pmul(pmul([zero, one], [-one, one]), pmul([-v6, one], [-V8_, one]))
    p1 = pmul([zero, one], pmul([-v6, one], [-V8_, one])); d1 = (1-v6)*(1-V8_)
    p2 = pmul([zero, one], pmul([-one, one], [-V8_, one])); d2 = v6*(v6-1)*(v6-V8_)
    p3 = pmul([zero, one], pmul([-one, one], [-v6, one])); d3 = V8_*(V8_-1)*(V8_-v6)
    l = padd(padd(pscale(d2*d3, p1), pscale(DH6*d1*d3, p2)), pscale(DH8*d1*d2, p3))
    V8 = [N, pmul([zero, one], N), l]
    cols = [coeffs16(J(f)) for f in V8]+[coeffs16(pmul([-v9, one], f)) for f in V8]
    # rank 5: drop one (J l is independent generically); use the first five columns
    nu9 = left_kernel_row(cols[:5])
    chk = [app(nu9, coeffs_to_poly(c)) for c in cols] if False else None
    Lt = [zero]+[C(LEG[k])*a**(k+1) for k in range(6)]
    E2 = app(nu9, Lt)
    e = [app(nu9, f) for f in V8]
    f1 = padd(pscale(e[2], N), pscale(-e[0], l)); f2 = padd(pscale(e[2], V8[1]), pscale(-e[1], l))
    vecs = [coeffs16(J(f1)), coeffs16(J(f2)), coeffs16(pmul([-v10, one], f1)), coeffs16(pmul([-v10, one], f2))]
    # E3: rank of vecs + Lt <= 4; take the minor without the row of tau^6 (moment index 5)
    allv = vecs+[coeffs16(Lt)]
    E3 = det([[col[k] for col in allv] for k in range(5)])
    # nu10: kernel rows of the 4 vectors: functionals with moment 6 = 0 (index 5): solve on moments 1..5 with one more
    # normalization: moment 1 = 1 -> 4 x 4 system on moments 2..5 (Cramer)
    A4 = [[vecs[j][k] for k in range(1, 5)] for j in range(4)]       # unknown moments index 1..4 (tau^2..tau^5)
    rhs = [-vecs[j][0] for j in range(4)]
    D4 = det(A4)
    mom = []
    for k in range(4):
        Ak = [row[:k]+[rhs[j]]+row[k+1:] for j, row in enumerate(A4)]
        mom.append(det(Ak))
    nu10 = [D4]+mom+[zero]                                            # D4 * (1, m2, m3, m4, m5, 0)
    f5 = padd(pscale(app(nu10, f2), f1), pscale(-app(nu10, f1), f2))
    return dict(E2=E2, E3=E3, f5=f5, nu9=nu9, e=e, D4=D4, cols=cols)
def strip(f, keep):
    c, fl = f.factor(); main = one; rem = []
    for g, m in fl:
        if any(g.degrees()[i] > 0 for i in keep): main = main*g**m
        else: rem.append(g)
    return main, rem
