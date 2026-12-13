"""Independent derivation of s, p from the rank condition rank(g, tg, Jg, mJq, tb) <= 4 (all in t^2 P).

Method (no Groebner basis): W = <g, tg, Jg>; mJq = p a1 + s a2 + a3, tb = p b1 + s b2 + b3 with
a1 = Jq, a2 = -tJq, a3 = t^2 Jq, b1 = tq, b2 = -t^2 q, b3 = t^3 q.  If dim W = 3, rank <= 4 means
lam*mJq + mu*tb in W for some (lam:mu), i.e. p A1 + s A2 + A3 = 0 modulo W, A_i = lam a_i + mu b_i.
So D(lam,mu) = det[g,tg,Jg,A1,A2,A3] = 0, a cubic form in (lam,mu).
"""
import sympy as S, itertools, time
from gbsetup import k, s, p, t, q, g, Jop, poly, d, P, Snum, cubic

T0 = time.perf_counter()
lam, mu = S.symbols('lam mu')
Jq = S.expand(Jop(q))
co = lambda e: poly(e, 8)[2:8]           # coordinates on t^2..t^7
for e in (g, t*g, Jop(g), Jq, t*q):
    assert poly(e, 8)[0] == 0 and poly(e, 8)[1] == 0   # all in t^2 P
Wm = [co(g), co(t*g), co(Jop(g))]
a = [co(Jq), co(-t*Jq), co(t**2*Jq)]
bb = [co(t*q), co(-t**2*q), co(t**3*q)]
A = [[lam*x + mu*y for x, y in zip(a[i], bb[i])] for i in range(3)]

# 1. dim W = 3 for every k: gcd of the 3x3 minors of W is a constant
Wmat = S.Matrix(Wm)
mins = [S.factor(Wmat[:, list(ix)].det()) for ix in itertools.combinations(range(6), 3)]
gW = S.Poly(S.gcd_list([x for x in mins if x != 0]), k)
print('gcd of 3x3 minors of W:', gW.as_expr())
assert gW.degree() == 0

# 2. the cubic form D
D = S.factor(S.Matrix(Wm + A).det(method='berkowitz'))
print('D =', D)

# 3. solve for (p, s) on each factor
fl = S.factor_list(D, lam, mu)
print('factors of D:', [(S.factor(f), e) for f, e in fl[1]])
print('elapsed', round(time.perf_counter() - T0, 2))
quad = [f for f, e in fl[1] if S.Poly(f, lam, mu).total_degree() == 2][0]
assert S.expand(D + k**2*(lam + 2*mu)*quad/3483648000) == 0
# the quadratic is cubic*(lam^2 + 21 lam mu) + 18*(106k^3-231k^2+133k-15) mu^2
assert S.expand(quad - cubic*(lam**2 + 21*lam*mu) - 18*(106*k**3 - 231*k**2 + 133*k - 15)*mu**2) == 0


def solve_ps(lv, mv, mod=None):
    """Cramer on 5 of the 6 coordinate equations of [W, A1, A2] x = -A3; returns (p, s, minor) per row choice"""
    Am = [[x.subs({lam: lv, mu: mv}) for x in row] for row in A]
    M = S.Matrix(Wm + Am[:2]).T          # 6 x 5
    rhs = -S.Matrix(Am[2])
    out = []
    for drop in range(6):
        rows = [i for i in range(6) if i != drop]
        Mr = M.extract(rows, list(range(5)))
        den = S.expand(Mr.det(method='berkowitz'))
        num = []
        for col in (3, 4):
            Mc = Mr.copy(); Mc[:, col] = rhs.extract(rows, [0])
            num.append(S.expand(Mc.det(method='berkowitz')))
        out.append((num[0], num[1], den, drop))
    return out

# 4. root lam = -2 mu (mu = 1)
sols = solve_ps(-2, 1)
for pn, sn, den, drop in sols:
    if den != 0:
        # p = pn/den, s = sn/den; compare with P/d, S/d
        print('lam=-2mu, dropped row', drop, ': den =', S.factor(den))
        assert S.expand(pn*d - P*den) == 0 and S.expand(sn*d - Snum*den) == 0
gden = S.gcd_list([den for _, _, den, _ in sols if den != 0])
print('lam=-2mu: p = P/d, s = S/d from every nonzero 5x5 minor; gcd of the minors:', S.factor(gden))
# consistency: the full 6x6 system is consistent (D = 0 there), checked by substituting
x = [S.Matrix(Wm).T, ]
# 5. roots of the quadratic (mu = 1; mu = 0 is a root only if cubic(k) = 0)
L = S.symbols('L')
qL = S.Poly(quad.subs({lam: L, mu: 1}), L)
sols = solve_ps(L, 1)
for pn, sn, den, drop in sols:
    dr = S.Poly(den, L).prem(qL) if den != 0 else S.Poly(0, L)
    pr = S.Poly(pn, L).prem(qL)
    print('quadratic roots, dropped row', drop, ': p numerator prem quad =', S.factor(pr.as_expr()),
          '| minor prem quad =', S.factor(dr.as_expr()))
print('elapsed', round(time.perf_counter() - T0, 2))

# 6. special points
# (i) linear branch, d(k) = 0: then [W,A1,A2] has all 5x5 minors divisible by d; show that A3 is not in the span,
#     i.e. some 5x5 minor of [W,A1,A2,A3] that uses A3 is coprime to d (rank 5 > rank of [W,A1,A2]).
print('factor d:', S.factor_list(d))
Am = [[x.subs({lam: -2, mu: 1}) for x in row] for row in A]
M6 = S.Matrix(Wm + Am).T              # 6 x 6, columns g,tg,Jg,A1,A2,A3
M5 = S.Matrix(Wm + Am[:2]).T
all5 = [S.expand(M5.extract([i for i in range(6) if i != r], list(range(5))).det(method='berkowitz')) for r in range(6)]
assert all(S.rem(x, d, k) == 0 for x in all5)
ok = False
for cols in itertools.combinations(range(6), 5):
    if 5 not in cols: continue
    for r in range(6):
        mnr = S.expand(M6.extract([i for i in range(6) if i != r], list(cols)).det(method='berkowitz'))
        if mnr != 0 and S.degree(S.gcd(mnr, d), k) == 0:
            ok = (cols, r); break
    if ok: break
print('(i) d = 0: [W,A1,A2] minors all divisible by d; a minor with A3 coprime to d:', ok)
assert ok
# (ii) quadratic branch: points (k, L) where all six minors vanish mod quad
nums = []
for pn, sn, den, drop in sols:
    dr = S.Poly(S.numer(S.together(S.Poly(den, L).prem(qL).as_expr())), L)
    nums.append(dr)
res = [S.factor(S.resultant(qL.as_expr(), x.as_expr(), L)) for x in nums]
R2 = S.gcd_list(res)
print('(ii) gcd over the minors of Res_L(quad, minor):', S.factor(R2))
print('elapsed', round(time.perf_counter() - T0, 2))
c3 = 12*k**3 - 32*k**2 + 51*k - 7
assert S.rem(S.expand(R2), c3, k) == 0 and S.Poly(c3, k).is_irreducible
# at the common points of quad(L) = 0 and c3(k) = 0, show rank[W,A1,A2,A3] = 5 while rank[W,A1,A2] <= 4:
Am = [[x.subs({lam: L, mu: 1}) for x in row] for row in A]
M6 = S.Matrix(Wm + Am).T
ok = False
for cols in itertools.combinations(range(6), 5):
    if 5 not in cols: continue
    for r in range(6):
        mnr = S.expand(M6.extract([i for i in range(6) if i != r], list(cols)).det(method='berkowitz'))
        if mnr == 0: continue
        mr = S.Poly(S.numer(S.together(S.Poly(mnr, L).prem(qL).as_expr())), L)
        rr = S.resultant(qL.as_expr(), mr.as_expr(), L)
        if S.degree(S.gcd(rr, c3), k) == 0:
            ok = (cols, r); break
    if ok: break
print('(ii) c3 = 0: a minor of [W,A1,A2,A3] using A3, nonzero at all common points:', ok)
assert ok
print('elapsed', round(time.perf_counter() - T0, 2))

# 7. p = 0, by resultants in s (independent of the Groebner basis of rank.py)
x0 = [e.subs(p, 0) for e in co(S.expand((t**2 - s*t)*Jq))]
y0 = [e.subs(p, 0) for e in co(S.expand(t*(t**2 - s*t)*q))]
bq = poly(S.expand((t**2 - s*t)*q), 8)
assert bq[0] == 0 and bq[1] == 0
b0 = bq[2:8]
mins = []
for last in (y0, b0):
    M = S.Matrix(Wm + [x0, last])
    for ix in itertools.combinations(range(6), 5):
        e = S.expand(M[:, list(ix)].det(method='berkowitz'))
        if e != 0: mins.append(e)
G0 = S.gcd_list(mins)
print('p = 0: common factor of all minors:', S.factor(G0))
withs = [e for e in mins if S.degree(e, s) > 0]
e0 = withs[0]
rr = [S.resultant(e0, e, s) for e in withs[1:]]
rr = [r for r in rr if r != 0]
noS = [e for e in mins if S.degree(e, s) == 0]
Gk = S.gcd_list(rr + noS)
print('p = 0: gcd of resultants in s (and s-free minors):', S.factor(Gk))
guard = k*(k - 1)*cubic
# every root of Gk must be a root of the guard, unless e0 vanishes identically in s there (then check separately)
lc = S.Poly(e0, s).all_coeffs()
print('p = 0: coefficients of e0 in s:', [S.factor(x) for x in lc])
print('elapsed', round(time.perf_counter() - T0, 2))
# note: prem(f, quad) = cubic(k)^e f - h quad (pseudo-remainder in Z[k][L]); cubic(k) != 0 under the guards,
# so at a root L of quad, prem(f) = 0 iff f = 0.
for pn, sn, den, drop in sols:
    assert S.Poly(pn, L).prem(qL).is_zero
print('quadratic branch: the numerator of p is divisible by quad up to a power of cubic(k): p = 0 there (if the minor is nonzero)')
