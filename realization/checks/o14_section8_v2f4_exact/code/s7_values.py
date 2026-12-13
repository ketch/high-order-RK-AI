"""Step 7: the values left by cert_v2f4.py, inside the same chart (rows 1,3,4,5).
For b0 = 6, 7, 8 and for b a root of the cubic (over Q(beta)), with k a root of P_2(b0, k) (k != 0):
  * is u(b0, k) != 0 (so the chart determines g up to scale)?
  * the common roots gamma = c/k of r_2, r_3 (at b0 = 6 these vanish identically);
  * does rho_1(b0, k, gamma k) vanish there, i.e. does the chart system rho_1 = rho_2 = rho_3 = 0 have a
    solution?  (For b0 = 8 a 'no' excludes b = 8 directly; for the others a 'yes' is a consistency check:
    these b are where msolve finds solutions modulo primes.)
Usage: python3 s7_values.py"""
import pickle
import sympy as S

d = pickle.load(open('rho.pkl', 'rb'))
h = pickle.load(open('homog_1345.pkl', 'rb'))
b, k, c, gm, be = S.symbols('b k c gamma beta')
ch = d['charts'][(1, 3, 4, 5)]
rho1 = sum(cf * b**m[0] * k**m[1] * c**m[2] for m, cf in ch['polys']['rho1'].items())
u = [S.sympify(x) for x in ch['u']]
P2 = S.sympify(d['P2'])
r2 = S.sympify(h['r2'], locals={'gamma': gm}); r3 = S.sympify(h['r3'], locals={'gamma': gm})
cub = 17 * b**3 - 199 * b**2 + 96 * b + 3312


# rational values
for b0 in (6, 7, 8):
    Pk = S.Poly(P2.subs(b, b0), k)
    facs = [f for f, e in S.factor_list(Pk.as_expr())[1] if S.degree(f, k) > 0 and f != k]
    print('=== b = %d: P_2(b,k) factors (k != 0):' % b0, facs)
    for Q in facs:
        Qp = S.Poly(Q, k)
        # u != 0 at the roots of Q?
        gu = Qp
        for x in u:
            gu = S.gcd(gu, S.Poly(S.expand(x.subs(b, b0)), k))
        print('   gcd(u(b,k), Q) =', gu.as_expr(), '(1 means u != 0 at every root)')
        a2 = S.expand(r2.subs(b, b0)); a3 = S.expand(r3.subs(b, b0))
        if b0 == 6:   # rho_2 = rho_3 = 0 identically here (factor b - 6); only rho_1 restricts
            a2 = a3 = 0
        if a2 == 0 and a3 == 0:
            print('   rho_2, rho_3 vanish identically (factor b - 6): gamma is not restricted by them')
            # rho_1(b0, k, c) with Q(k) = 0: does it vanish identically in c?
            p1 = S.Poly(S.expand(rho1.subs(b, b0)), c)
            rems = [S.rem(S.Poly(cf, k), Qp) for cf in p1.all_coeffs()]
            print('   rho_1 mod Q(k) identically zero in c:', all(r_.is_zero for r_ in rems))
            continue
        g = S.gcd(S.Poly(a2, gm), S.Poly(a3, gm))
        print('   gcd_gamma(r_2, r_3) =', S.factor(g.as_expr()))
        if g.degree() == 0:
            print('   no common gamma: excluded by r_2, r_3 alone')
            continue
        for G, e in S.factor_list(g.as_expr())[1]:
            if S.degree(G, gm) == 0:
                continue
            res = S.resultant(G, S.expand(rho1.subs({b: b0, c: gm * k})), gm)
            gg = S.gcd(S.Poly(res, k), Qp)
            print('   factor', G, ': gcd(Res_gamma(G, rho_1(b,k,gamma k)), Q(k)) =', gg.as_expr(),
                  '->', 'NO common solution' if gg.degree() == 0 else 'common solution(s)')

# the cubic: eliminate beta by resultants
print('=== b = root of the cubic 17b^3 - 199b^2 + 96b + 3312')
Pk = S.factor_list(S.resultant(cub, P2, b))[1]
print('   Res_b(cubic, P_2) factors (k):', [(S.degree(f, k), e) for f, e in Pk])
g23 = S.gcd(S.Poly(r2, gm, b), S.Poly(r3, gm, b))
print('   gcd over Q[b] of r_2, r_3 (as polynomials in gamma, b):', S.factor(g23.as_expr()))
# common gamma over Q(beta): subresultant / gcd modulo the cubic
dom = S.QQ.algebraic_field(S.CRootOf(cub, 0))
bb = S.CRootOf(cub, 0)
A2 = S.Poly(r2.subs(b, bb), gm, domain=dom); A3 = S.Poly(r3.subs(b, bb), gm, domain=dom)
G = S.gcd(A2, A3)
print('   gcd over Q(beta) of r_2, r_3 has degree', G.degree(), 'in gamma')
