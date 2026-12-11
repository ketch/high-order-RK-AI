"""b1_orbits.py : branch 1 (A1 with one endpoint), prefix tests on every (b,k) orbit.

Usage: b1_orbits.py GFILE.  Input: GFILE (b-eliminant, ascending integer coefficients, see NOTES.md) and
b1_polys.txt (P1(b,kc) = endpoint_opening.curve(1) of ChatGPT, kc = physical central node).
1. R(k) = Res_b(g, P1) over Z, factored over Q.  For every irreducible factor H(k) other than k and
   k-1 (README Sec. 8: k != 0, 1) of multiplicity one, the compatible pair (b,k) is one Galois
   orbit (README Sec. 8 'Checking the finite orbits').
2. At a degree-one place (prime p, simple root K of H, root B of g with gcd(g, P1(.,K)) linear)
   compute the left quintic f (physical, central nodes 0,K) and the partner g0 from the six middle
   moment rows (rank 4 required), as in ChatGPT's endpoint_places.py.
3. Opposite end: prefix.diagnostics(g0, f, K, p, zero_edge=True) = the eight opening tests of
   README Sec. 6 (I/II, alpha/beta, F2/F4) with the F2 row B(J^2 h, J f).  Left end: the same eight
   tests with the roles exchanged, diagnostics(f, g0, K, p, zero_edge=True).
   An end 'fails' a test when the Macaulay matrix of its projective opening system has full column
   rank modulo p in some multidegree (no projective zero over the number field, README Sec. 6 lifting
   argument).  With controls=True each failed test also prints a one-generator deletion control.
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'cgpt_copy'))
os.environ.setdefault('QUOTIENT_LIB', os.path.join(os.path.dirname(os.path.abspath(__file__)), 'quotient.so'))
import flint
import sympy as S
from endpoint_pair import shape
from endpoint_opening import middle_row
from prefix import diagnostics
from double_controls import null
from drop import red

ctx = flint.fmpz_mpoly_ctx.get(('b', 'k'), 'lex')
bb, kk = ctx.gens()
gco = list(map(int, open(sys.argv[1]).read().split()))
gall = flint.fmpz_poly(gco)
_, gfac = gall.factor()
print('b-eliminant: degree', gall.degree(), 'factors over Q (degree, multiplicity):', sorted((f.degree(), e) for f, e in gfac), flush=True)
L = dict(l.split(' ', 1) for l in open('b1_polys.txt').read().splitlines())
P1s = S.Poly(S.sympify(L['P1'].replace('^', '**')), S.Symbol('b'), S.Symbol('kc'))
P1 = ctx.from_dict({(i, j): int(a) for (i, j), a in P1s.terms()})


def roots_mod(poly, p):
    a = flint.nmod_poly([int(c) % p for c in poly.coeffs()], p)
    if a.degree() <= 0:
        return []
    out = []
    for h, e in a.factor()[1]:
        if e == 1 and h.degree() == 1:
            out.append(int(-h[0]*(h[1]**-1)) % p if False else int((-int(h[0])*pow(int(h[1]), -1, p)) % p))
    return out


def P1_at_k(K, p):
    # polynomial in b modulo p
    co = {}
    for (i, j), a in P1s.terms():
        co[i] = (co.get(i, 0) + int(a)*pow(K, j, p)) % p
    n = max(co)
    return flint.nmod_poly([co.get(i, 0) for i in range(n + 1)], p)


def place(H, gco):
    for p in S.primerange(int(os.environ.get("PSTART", "1009")), 40000):
        if gco[-1] % p == 0 or int(H.coeffs()[-1]) % p == 0:
            continue
        Bs = roots_mod(flint.fmpz_poly(gco), p)
        if not Bs:
            continue
        for K in roots_mod(H, p):
            if K % p in (0, 1):
                continue
            Pk = P1_at_k(K, p)
            gg = flint.nmod_poly([c % p for c in gco], p).gcd(Pk)
            if gg.degree() != 1:
                continue
            B = int((-int(gg[0])*pow(int(gg[1]), -1, p)) % p)
            assert B in Bs
            return p, B, K
    raise ValueError('no place')


from endpoint_pair import shape as _shape
results = []
for gpoly, _e in gfac:
    gco = [int(x) for x in gpoly.coeffs()]
    F5 = _shape(1, 5, S.Symbol('b'))[5]
    if gpoly.degree() == 1:
        B0 = S.Rational(-gco[0], gco[1])
        if S.sympify(F5).subs(S.Symbol('b'), B0) == 0:
            print('factor b -', B0, ': F_5 = 0 (README Sec. 8: degree five required), excluded', flush=True)
            results.append(('b=%s' % B0, 'F5=0')); continue
    g = sum((flint.fmpz(c)*bb**i for i, c in enumerate(gco)), ctx.from_dict({}))
    R = g.resultant(P1, 'b')
    d = R.to_dict()
    deg = max(m[1] for m in d)
    Rk = flint.fmpz_poly([int(d.get((0, i), 0)) for i in range(deg + 1)])
    cont, fac = Rk.factor()
    print('b-factor of degree', gpoly.degree(), ': Res_b(g, P1) degree', Rk.degree(), 'factors', sorted((f.degree(), e) for f, e in fac), flush=True)
    for H, e in fac:
        if list(H.coeffs()) in ([0, 1], [-1, 1]):
            print('  skip factor', H, '(k = 0 or 1, excluded in README Sec. 8)', flush=True); continue
        assert e == 1 or gpoly.degree() == 1, ('multiplicity', H.degree(), e)
        p, B, K = place(H, gco)
        f = [red(z, p)*pow(K, 5 - j, p) % p for j, z in enumerate(shape(1, 5, B))]
        M = [[red(z, p) for z in middle_row(f, j, l)] for l in range(1, 4) for j in range(4 - l)]
        g0 = null(M, p)
        if g0 is None:
            print('  orbit deg', H.degree(), 'place', (p, B, K), ': middle rows of rank 5, no partner', flush=True)
            results.append((gpoly.degree(), H.degree(), 'no partner')); continue
        rank = S.polys.matrices.DomainMatrix.from_list(M, S.GF(p)).rank()
        assert rank == 4, rank
        g0 = [0] + g0
        bad_opp = diagnostics(g0, f, K, p, controls=True, zero_edge=True)
        bad_left = diagnostics(f, g0, K, p, controls=True, zero_edge=True)
        print('  orbit: b-factor degree', gpoly.degree(), 'node factor degree', H.degree(), 'place', (p, B, K),
              'opposite end unexcluded tests', bad_opp, 'left end unexcluded tests', bad_left, flush=True)
        results.append((gpoly.degree(), H.degree(), bad_opp, bad_left))
print('SUMMARY', results, flush=True)
