"""Own exact checks of ChatGPT's reconstructed integer cover (file `integer-system`, written by
round4/endpoint_cover.py assemble).  Independent of ChatGPT's verifiers except for the input file.

Layout of the file (read from endpoint_cover.py): 12 integer matrices, each 'n m' then n rows of m
integers; matrix k, row j, column i is the coefficient of Y^j w^i.
  A0  = P   = 2 H_f m      (41 rows)        A1..A5  = U_1..U_5  (f-coordinates t^1..t^5)
  A6..A10 = V_1..V_5 (g-coordinates)        A11 = H = H_g (one row, 126 coefficients)
Checks:
 C1  leading row of P is 2 H(1-w); deg H = 125; H(0) H(1) != 0.
 C2  content of P in Q[w] (gcd of its 41 coefficient polynomials) is a constant.
 C3  h(U) = P_Y, y(U) = Y P_Y mod P, h(V) = H P_Y exactly (h = (1,3,-4,7,13), y = (5,-2,9,4,-7)).
 C4  each of the eight central forms, REGENERATED here from B(op f, g) (not read from the file),
     satisfies B_k(w; U, V) = 0 modulo P (exact divisibility in Z[Y, w] by the primitive part).
 C5  factorization of P(0, Y) over Q with multiplicities.
 C6  own Newton-Puiseux tree at w = 0: for every terminal edge factor, (ramification e, degree d),
     and the total number of sheets.
usage: python own_cover_checks.py integer-system [C1 C2 ...]
"""
import sys, time
from fractions import Fraction as Fr
import flint
import sympy as sp

def read(fn):
    toks = open(fn).read().split()
    pos = 0; mats = []
    for k in range(12):
        n, m = int(toks[pos]), int(toks[pos+1]); pos += 2
        mats.append([[int(toks[pos + j*m + i]) for i in range(m)] for j in range(n)]); pos += n*m
    return mats

hv = (1, 3, -4, 7, 13); yv = (5, -2, 9, 4, -7)
fn = sys.argv[1]; which = sys.argv[2:] or ['C1', 'C2', 'C3', 'C4', 'C5', 'C6']
t0 = time.time()
A = read(fn)
P, U, V, Hm = A[0], A[1:6], A[6:11], A[11]
H = Hm[0]
ctx = flint.fmpz_mpoly_ctx.get(('Y', 'w'), 'lex')
def mp(M):
    d = {}
    for j, row in enumerate(M):
        for i, c in enumerate(row):
            if c: d[(j, i)] = c
    return ctx.from_dict(d)
Wp = flint.fmpz_poly
print('read', fn, 'sizes', [(len(M), len(M[0])) for M in A], '%.1fs' % (time.time() - t0), flush=True)

if 'C1' in which:
    Hp = Wp(H)
    Hf = Hp(Wp([1, -1]))           # H(1-w)
    lead = Wp(P[40])
    print('C1 deg H =', Hp.degree(), '; leading row of P == 2 H(1-w):', lead == 2*Hf,
          '; H(0) =', Hp(0) != 0 and 'nonzero', '; H(1) =', Hp(1) != 0 and 'nonzero')
    assert lead == 2*Hf and Hp.degree() == 125 and Hp(0) != 0 and Hp(1) != 0 and len(P) == 41

if 'C2' in which:
    g = Wp(P[0])
    for row in P[1:]:
        g = g.gcd(Wp(row))
    print('C2 content of P in Z[w]:', g, '; degree', g.degree())
    assert g.degree() == 0

if 'C3' in which or 'C4' in which:
    Pm = mp(P); Um = [mp(M) for M in U]; Vm = [mp(M) for M in V]; Hpoly = ctx.from_dict({(0, i): c for i, c in enumerate(H) if c})
    Y, w = ctx.gens()
    PY = Pm.derivative(0)
if 'C3' in which:
    hU = sum((c*u for c, u in zip(hv, Um)), ctx.from_dict({}))
    yU = sum((c*u for c, u in zip(yv, Um)), ctx.from_dict({}))
    hV = sum((c*v for c, v in zip(hv, Vm)), ctx.from_dict({}))
    # Y P_Y has Y-degree 40; its remainder modulo P (leading coefficient 2 H_f) is Y P_Y - 40 P.
    r1, r2, r3 = hU - PY, yU - (Y*PY - 40*Pm), hV - Hpoly*PY
    print('C3 h(U)-P_Y == 0:', r1.is_zero(), '; y(U)-(Y P_Y - 40 P) == 0 (i.e. y(U) = Y P_Y mod P):', r2.is_zero(), '; h(V)-H P_Y == 0:', r3.is_zero(), flush=True)
    assert r1.is_zero() and r2.is_zero() and r3.is_zero()
if 'C4' in which:
    t, ws = sp.symbols('t w')
    def J(a): return sp.integrate(a, (t, 0, t))
    def B(a, b): return sp.expand(sp.integrate(sp.expand(a*b.subs(t, 1 - t)), (t, 0, 1)))
    L = lambda a: sp.expand((t - ws)*a)
    ops = [lambda a: L(a), lambda a: L(t*a), lambda a: L(J(a)), lambda a: L(t*t*a), lambda a: L(t*J(a)),
           lambda a: J(J(a)), lambda a: sp.expand(t*J(J(a))), lambda a: J(J(J(a)))]
    cont = Pm.content(); Pprim = Pm / ctx.from_dict({(0, 0): int(cont)}) if int(cont) != 1 else Pm
    print('C4 integer content of P:', cont, flush=True)
    for k, op in enumerate(ops):
        M = [[sp.Poly(B(op(t**i), t**j), ws) for i in range(1, 6)] for j in range(1, 6)]
        den = sp.ilcm(*[sp.Rational(c).q for row in M for e in row for c in e.all_coeffs()])
        s = ctx.from_dict({})
        for j in range(5):
            for i in range(5):
                cs = (M[j][i]*den).all_coeffs()[::-1]   # ascending in w
                cw = ctx.from_dict({(0, d): int(c) for d, c in enumerate(cs) if c})
                if not cw.is_zero():
                    s += cw*Um[i]*Vm[j]
        q, r = divmod(s, Pprim)
        # exact divisibility: s == q*P with zero remainder
        exact = r.is_zero() and (q*Pprim - s).is_zero()
        print('C4 central form %d: B(w;U,V) divisible by P: %s  (%.1fs)' % (k + 1, exact, time.time() - t0), flush=True)
        assert exact

if 'C5' in which or 'C6' in which:
    P0 = Wp([row[0] for row in P])
    c, facs = P0.factor()
    print('C5 P(0,Y): content', c, '; factors (ascending coefficients, multiplicity):',
          [(list(map(int, f.coeffs())), m) for f, m in facs], '; total degree', sum(f.degree()*m for f, m in facs))
    lam = [Fr(a, b) for a, b in zip(yv, hv)]
    for f, m in facs:
        if f.degree() == 1:
            r = Fr(-int(f.coeffs()[0]), int(f.coeffs()[1]))
            print('   root', r, 'mult', m, '; equals y_i/h_i of the monomial t^%d' % (lam.index(r) + 1) if r in lam else '; not a monomial value')

if 'C6' in which:
    from math import comb
    Q = flint.fmpq_poly
    def val(p):
        for i, c in enumerate(p.coeffs()):
            if c != 0: return i
        return None
    def shiftX(C, r):
        # C[i] = coefficient of X^i (fmpq_poly in t); returns the coefficients of C(t, X + r)
        n = len(C); out = []
        for k in range(n):
            s = Q([])
            for i in range(k, n):
                if not C[i].is_zero():
                    s += C[i]*(comb(i, k)*r**(i - k))
            out.append(s)
        return out
    def hull_edges(C, m):
        v = [None if C[i].is_zero() else val(C[i]) for i in range(m + 1)]
        assert v[m] == 0 and all(x is None or x > 0 for x in v[:m]), v
        pts = [(i, v[i]) for i in range(m + 1) if v[i] is not None]
        hull = []
        for p in pts:
            while len(hull) >= 2 and (hull[-1][1] - hull[-2][1])*(p[0] - hull[-1][0]) >= (p[1] - hull[-1][1])*(hull[-1][0] - hull[-2][0]):
                hull.pop()
            hull.append(p)
        return list(zip(hull, hull[1:]))
    leaves = []
    def follow(C, m, e, path):
        for (j, vj), (k, vk) in hull_edges(C, m):
            sl = Fr(vj - vk, k - j); l, h = sl.numerator, sl.denominator
            E = [0]*(k - j + 1)
            for i in range(j, k + 1):
                if not C[i].is_zero() and val(C[i]) == vj - (i - j)*sl:
                    E[i - j] = C[i].coeffs()[val(C[i])]
            _, facs = Q(E).factor()
            assert sum(f.degree()*mu for f, mu in facs) == k - j and Q(E).coeffs()[0] != 0
            for f, mu in facs:
                rec = path + [(l, h, tuple(str(c) for c in f.coeffs()), mu)]
                if mu == 1:
                    leaves.append((e*h, f.degree(), rec)); continue
                assert h == 1 and f.degree() == 1, ('nonrational or ramified multiple edge root', rec)
                rho = -f.coeffs()[0]/f.coeffs()[1]
                depth = vj + j*l          # X = t^l Z, divide by t^depth, then Z = rho + X'
                D = []
                for i in range(len(C)):   # all rows: higher rows feed lower ones after the shift
                    cs = (C[i]*Q([0]*(i*l) + [1])).coeffs() if not C[i].is_zero() else []
                    assert all(c == 0 for c in cs[:depth]), ('negative power', i)
                    D.append(Q(cs[depth:]))
                follow(shiftX(D, rho), mu, e*h, rec)
    C = [Q(row) for row in P]
    _, facs0 = Q([row[0] for row in P]).factor()
    for f, m in facs0:
        rec = [(0, 1, tuple(str(c) for c in f.coeffs()), m)]
        if m == 1:
            leaves.append((1, f.degree(), rec)); continue
        assert f.degree() == 1
        follow(shiftX(C, -f.coeffs()[0]/f.coeffs()[1]), m, 1, rec)
    print('C6 number of terminal factors', len(leaves), '; sheets', sum(d for e, d, _ in leaves))
    for e, d, rec in leaves:
        print('   e=%d d=%d path (l, h, edge factor ascending, multiplicity):' % (e, d), rec)
print('done %.1fs' % (time.time() - t0))
