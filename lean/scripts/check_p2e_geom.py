"""Independent check (part e checker) of thm:A Step 5 (geometric family), Appendix A, and the
certificate files p2e_bezout_R{1..4}.json, p2e_geom_data.json and the arrays in
p2e_proto_R1_chain.lean.  Own code: does not import p2e_*.py.

Methods (different from part e's Sylvester-adjugate/CRT path):
  * every object is re-derived from the definitions in SystemA (moments <t^k>_p = k!/((p+1)...(p+k+1)),
    cleared by explicit products), with sympy;
  * Res_y of two quadratics by the closed formula (a2 b0 - a0 b2)^2 - (a2 b1 - a1 b2)(a1 b0 - a0 b1);
  * Res_x by exact integer Sylvester determinants (fraction-free Bareiss, own code) at more integer
    values of nu than the degree bound, compared with the stored resultant polynomial;
  * certificate identities U*A + V*B = D by own dict-based integer polynomial multiplication;
  * factorizations by exact division by f, g*, P10 and (nu+l).
"""
import json, re, ast, sys, time
import sympy as sp

T0 = time.time()
nu, x, y, t, c8 = sp.symbols('nu x y t c8')
FAIL = []


def ok(cond, msg):
    print(('ok   ' if cond else 'FAIL ') + msg, flush=True)
    if not cond:
        FAIL.append(msg)


def mom(k, p):
    r = sp.Integer(sp.factorial(k))
    for l in range(1, k + 2):
        r = r / (p + l)
    return r


def brN(F, s, N):
    """(nu+s+1)...(nu+s+N+1) * <F>_{nu+s}, as an expanded polynomial (requires deg_t F <= N)."""
    P = sp.Poly(sp.expand(F), t)
    assert P.degree() <= N
    out = 0
    for (k,), cf in zip(P.monoms(), P.coeffs()):
        out += cf * sp.factorial(k) * sp.prod([nu + s + l for l in range(k + 2, N + 2)])
    return sp.expand(out)


f = 17*nu**3 - 56*nu**2 - 619*nu - 942
gs = 17*nu**3 - 5*nu**2 - 680*nu - 1600
e = 1019*nu**3 + 1387*nu**2 - 13031*nu - 25663
P10 = (181897*nu**10 + 3754408*nu**9 + 89596044*nu**8 + 1275659528*nu**7 + 13565439206*nu**6
       + 110529346632*nu**5 + 610179068588*nu**4 + 2120860570232*nu**3 + 4421968363929*nu**2
       + 5053769416720*nu + 2436961000000)


def harmless(ex):
    ex = sp.factor(sp.together(ex))
    if ex == 0 or ex.has(x) or ex.has(y) or ex.has(t):
        return False
    num, den = sp.fraction(ex)
    for part in (num, den):
        cst, facs = sp.factor_list(part, nu)
        for f_, m_ in facs:
            P = sp.Poly(f_, nu)
            if P.degree() != 1:
                return False
            l = P.nth(0) / P.nth(1)
            if not (l.is_integer and l >= 1):
                return False
    return True


def content_x(ex, gens=(x,)):
    """N_z: remove the content (in Z[nu]) w.r.t. the variables gens; returns (content, primitive)."""
    P = sp.Poly(sp.expand(ex), *gens)
    cs = P.coeffs()
    g = cs[0]
    for c_ in cs[1:]:
        g = sp.gcd(g, c_)
    g = sp.factor(g)
    return g, sp.expand(sp.cancel(ex / g))


# ---------- dict polynomials over Z (own arithmetic) ----------
def todict(ex, gens):
    P = sp.Poly(sp.expand(ex), *gens)
    return {m: int(c_) for m, c_ in zip(P.monoms(), P.coeffs())}


def jdict(lst, nvars):
    return {tuple(int(v) for v in it[:nvars]): int(it[nvars]) for it in lst}


def dmul(A, B):
    out = {}
    for ma, ca in A.items():
        for mb, cb in B.items():
            m = tuple(i + j for i, j in zip(ma, mb))
            out[m] = out.get(m, 0) + ca * cb
    return {m: c_ for m, c_ in out.items() if c_ != 0}


def dadd(A, B, sb=1):
    out = dict(A)
    for m, c_ in B.items():
        out[m] = out.get(m, 0) + sb * c_
    return {m: c_ for m, c_ in out.items() if c_ != 0}


def dsmul(A, B):
    return dmul(A, B)


def dstats(A):
    return dict(terms=len(A), maxbits=max(abs(c_).bit_length() for c_ in A.values()),
                deg=tuple(max(m[i] for m in A) for i in range(len(next(iter(A))))))


# ---------- integer Sylvester determinants ----------
def bareiss(M):
    M = [row[:] for row in M]
    n = len(M)
    sign, prev = 1, 1
    for k in range(n - 1):
        if M[k][k] == 0:
            for i in range(k + 1, n):
                if M[i][k] != 0:
                    M[k], M[i] = M[i], M[k]; sign = -sign; break
            else:
                return 0
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                M[i][j] = (M[i][j] * M[k][k] - M[i][k] * M[k][j]) // prev
        prev = M[k][k]
    return sign * M[n - 1][n - 1]


def coeffs_at(D, nu0, dx):
    """dict {(i_nu, j_x): c} -> list of x-coefficients (high to low) at nu = nu0, formal degree dx."""
    cs = [0] * (dx + 1)
    for (i, j), c_ in D.items():
        cs[dx - j] += c_ * nu0**i
    return cs


def sylv_det(ca, cb):
    m, n_ = len(ca) - 1, len(cb) - 1
    N = m + n_
    M = [[0] * N for _ in range(N)]
    for i in range(n_):
        for j, c_ in enumerate(ca):
            M[i][i + j] = c_
    for i in range(m):
        for j, c_ in enumerate(cb):
            M[n_ + i][i + j] = c_
    return bareiss(M)


def res_x_check(Ad, Bd, Rd, label):
    """Compare stored R(nu) with Sylvester determinants of A, B (dicts in (nu, x)) at enough points."""
    da = max(m[1] for m in Ad); db = max(m[1] for m in Bd)
    dna = max(m[0] for m in Ad); dnb = max(m[0] for m in Bd)
    bound = db * dna + da * dnb
    if Rd is not None:
        dr = max(m[0] for m in Rd)
        assert dr <= bound
    vals = []
    good = True
    for nu0 in range(-3 * bound // 2, -3 * bound // 2 + bound + 1):  # bound+1 distinct points
        v = sylv_det(coeffs_at(Ad, nu0, da), coeffs_at(Bd, nu0, db))
        vals.append(v)
        if Rd is not None:
            rv = sum(c_ * nu0**i for (i, _), c_ in Rd.items())
            if rv != v:
                good = False
    return bound, vals, good


def univ(Dd):
    return sp.Poly(sum(c_ * nu**m[0] for m, c_ in Dd.items()), nu)


def split_factors(Pnu, label):
    """Exact division by f, g*, P10, e and (nu+l); returns constant, exponents."""
    P = sp.Poly(Pnu, nu)
    exps = {}
    for name, F in (('f', f), ('g*', gs), ('P10', P10), ('e', e)):
        FP = sp.Poly(F, nu); k = 0
        while True:
            q_, r_ = sp.div(P, FP)
            if r_.is_zero:
                P = q_; k += 1
            else:
                break
        if k:
            exps[name] = k
    for l in range(-5, 40):
        FP = sp.Poly(nu + l, nu); k = 0
        while True:
            q_, r_ = sp.div(P, FP)
            if r_.is_zero:
                P = q_; k += 1
            else:
                break
        if k:
            exps[f'(nu+{l})'] = k
    return P, exps


def harmless_split(Pnu, label, expect):
    rest, exps = split_factors(Pnu, label)
    lin_ok = all(int(k[4:-1]) >= 1 for k in exps if k.startswith('(nu+'))
    special = {k: v for k, v in exps.items() if not k.startswith('(nu+')}
    good = rest.degree() == 0 and rest.as_expr() != 0 and lin_ok and special == expect
    ok(good, f'{label}: = {rest.as_expr()} * ' + ' * '.join(f'{k}^{v}' for k, v in exps.items())
       + f'  (expected exceptional factors {expect}, all linear factors nu+l with l>=1)')
    return exps


gj = json.load(open('p2e_geom_data.json'))
S = lambda z: sp.sympify(z, locals={'nu': nu, 'x': x, 't': t, 'y': y})

# ================= psi (geometric family) =================
print('== psi'); sys.stdout.flush()
H = sp.Matrix(4, 4, lambda i, j: mom(1 + i + j, nu))
dH = sp.factor(H.det())
ok(dH == sp.factor(3456 / ((nu+1)*(nu+2)**2*(nu+3)**3*(nu+4)**4*(nu+5)**4*(nu+6)**3*(nu+7)**2*(nu+8))),
   f'Hankel det [M_(1+i+j)] = {dH} (blueprint 4.1 table)')
psiN = S(gj['psiN'])
# psi_e is unique (Hankel det != 0); verify that psiN/144 satisfies the four moment equations
ok(all(sp.cancel(brN(t**(j + 1) * psiN, 0, 8) / sp.prod([nu + l for l in range(1, 10)]) - 144 * x**j) == 0
       for j in range(4)), '<t^(j+1) psiN> = 144 x^j (j=0..3): psiN = 144 psi_e (unique by the Hankel det)')
av = [sp.Poly(psiN, t).nth(i) / 144 for i in range(4)]
ok(all(sp.cancel(sp.Poly(psiN, t).nth(i) / ((nu+4)*(nu+5))).is_polynomial(nu, x) for i in range(4)),
   'every coefficient of psiN is a polynomial divisible by (nu+4)(nu+5)')
# eq:evaluation: <t psi F> = F(x) for F in P_3
ok(all(sp.cancel(sum(av[i] * mom(i + 1 + j, nu) for i in range(4)) - x**j) == 0 for j in range(4)),
   'eq:evaluation <t psi F> = F(x) on P_3')
# G1: (n+1)(n+2)(n+3)(144 a_i - n! psiN_i) = sum_j lam_ij E^psi_j with lam in Z[n];
# E^psi_j := sum_i a_i (i+j+1)! prod_{l=i+j+3}^{j+5}(n+l) - kappa prod_{l=1}^{j+5}(n+l) x^j, kappa = n!
A = sp.symbols('A0:4'); kap = sp.Symbol('kappa')
Ej = [sum(A[i] * sp.factorial(i + j + 1) * sp.prod([nu + l for l in range(i + j + 3, j + 6)]) for i in range(4))
      - kap * sp.prod([nu + l for l in range(1, j + 6)]) * x**j for j in range(4)]
Hp = sp.Matrix(4, 4, lambda j, i: sp.factorial(i + j + 1) * sp.prod([nu + l for l in range(i + j + 3, j + 6)]))
dHp = sp.factor(Hp.det(method='berkowitz'))
adjHp = Hp.adjugate(method='berkowitz')
Lam = sp.Matrix(4, 4, lambda i, j: sp.factor(sp.cancel(144 * (nu+1)*(nu+2)*(nu+3) * adjHp[i, j] / dHp)))
print('     det Hp =', dHp)
lam_poly = all(sp.factor(Lam[i, j]).is_polynomial(nu) and sp.fraction(sp.together(Lam[i, j]))[1].is_number
               for i in range(4) for j in range(4))
ok(lam_poly, 'G1: lambda = 144(n+1)(n+2)(n+3) Hp^-1 has entries in Q[nu]')
ok(max(sp.Poly(sp.expand(Lam[i, j]), nu).degree() for i in range(4) for j in range(4)) <= 3,
   'G1: lambda degree <= 3')
ok(all(all(c_.is_integer for c_ in sp.Poly(sp.expand(Lam[i, j]), nu).coeffs()) for i in range(4) for j in range(4)),
   'G1: lambda in Z[nu]')
G1ok = True
for i in range(4):
    lhs = sp.expand((nu+1)*(nu+2)*(nu+3) * (144 * A[i] - kap * sp.Poly(psiN, t).nth(i)))
    rhs = sp.expand(sum(Lam[i, j] * Ej[j] for j in range(4)))
    G1ok &= sp.expand(lhs - rhs) == 0
ok(G1ok, 'G1: (n+1)(n+2)(n+3)(144 a_i - n! psiN_i) = sum_j lam_ij E^psi_j (SystemA moments: Lmom = <.>/n!)')

# ================= h, J h, B_i, Theta, Gamma =================
print('== R1 objects'); sys.stdout.flush()
h = t*(t - x)*(2*t - x)
Jf = lambda F: sp.integrate(sp.expand(F), (t, 0, t))
Jh = Jf(h); J2h = Jf(Jh)
ok(sp.expand(Jh - t**2*(t - x)**2/2) == 0, 'Jh = t^2 (t-x)^2 / 2')
Bden = sp.prod([nu + l for l in range(1, 9)])
ok(sp.expand(Bden - S(gj['Bden'])) == 0, 'Bden = (nu+1)...(nu+8)')
BN = [brN(t**i * h, 0, 7) for i in range(5)]
ok(all(sp.expand(BN[i] - S(gj['BN'][i])) == 0 for i in range(5)), 'BN_i = (nu+1)..(nu+8) <t^i h> = json BN')
# SystemA R1 row: Lmom n (X^i (X - c8) (X - y) h) = 0, i < 3
ER1 = [brN(t**i * (t - c8) * (t - y) * h, 0, 7) for i in range(3)]
ok(all(sp.expand(ER1[i] - (BN[i+2] - (c8 + y)*BN[i+1] + c8*y*BN[i])) == 0 for i in range(3)),
   'E^R1_i = BN_{i+2} - (c8+y) BN_{i+1} + c8 y BN_i (cleared SystemA R1 row)')
HB = sp.Matrix(3, 3, lambda i, j: BN[i + j])
detB = sp.expand(HB.det(method='berkowitz'))
cof = [HB.cofactor(i, 2) for i in range(3)]
ok(sp.expand(sum(ER1[i] * cof[i] for i in range(3)) - detB) == 0, 'G5: det[BN_(i+j)] = sum_i E^R1_i cof(i,2)')
cQ1, Q1mine = content_x(detB)
Q1 = S(gj['Q1'])
ok(sp.expand(detB - S(gj['cQ1']) * Q1) == 0, f"G5: det[BN] = cQ1 * Q1 with cQ1 = {sp.factor(S(gj['cQ1']))}")
ok(harmless(S(gj['cQ1'])), 'cQ1 harmless')
ok(sp.Poly(Q1, x).degree() == 6, 'deg_x Q1 = 6')
ok(sp.expand(Q1mine - Q1) == 0 or sp.expand(Q1mine + Q1) == 0, f'Q1 = +-N_x(Theta) (own content {cQ1})')
IN = [sp.expand(BN[i + 1] - y * BN[i]) for i in range(3)]
GamN = sp.expand(IN[0] * IN[2] - IN[1]**2)
ok(sp.expand(IN[0] * (IN[2] - c8 * IN[1]) - IN[1] * (IN[1] - c8 * IN[0]) - GamN) == 0,
   'G6: IN0 (IN2 - c8 IN1) - IN1 (IN1 - c8 IN0) = Gamma numerator')
ok(all(sp.expand(ER1[i] - (IN[i + 1] - c8 * IN[i])) == 0 for i in range(2)), 'G6: E^R1_i = IN_{i+1} - c8 IN_i')
Gy = S(gj['Gy'])
ok(sp.expand(GamN - S(gj['cGy']) * Gy) == 0, f"G6: Gamma_N = cGy Gy, cGy = {sp.factor(S(gj['cGy']))}")
ok(harmless(S(gj['cGy'])), 'cGy harmless')
cG, _ = content_x(GamN, (x, y))
ok(sp.expand(cG - S(gj['cGy'])) == 0 or sp.expand(cG + S(gj['cGy'])) == 0, f'Gy is primitive in (x,y) (content {cG})')

# ================= Phi =================
print('== Phi'); sys.stdout.flush()
qN = sp.cancel((psiN - psiN.subs(t, y)) / (t - y))
PhiN = brN(sp.expand(qN * J2h), 0, 7)  # (nu+1)...(nu+8) * <q_N J^2 h>, q_N = 144 q_e
Py = S(gj['Py'])
rat = sp.factor(sp.cancel(PhiN / Py))
ok(harmless(rat), f'G7: (nu+1)..(nu+8) <q_N J^2h> = ({rat}) * Py  (harmless)')
ok(sp.Poly(Py, nu, x, y).degree(nu) == 7 and sp.Poly(Py, nu, x, y).degree(x) == 5 and sp.Poly(Py, nu, x, y).degree(y) == 2
   and len(sp.Poly(Py, nu, x, y).terms()) == 81, 'Py: 81 terms, deg (7,5,2)')
cP, _ = content_x(Py, (x, y))
ok(abs(cP) == 1 if cP.is_number else False, f'Py primitive in (x,y): content {cP}')
# SystemA overlap: q_y written out; check q_y J^2h with psi = kappa*psiN/144 equals kappa/144 * qN J^2h
a_s = sp.symbols('a0:4')
psiA = sum(a_s[i] * t**i for i in range(4))
qA = a_s[3]*t**2 + (a_s[2] + a_s[3]*y)*t + (a_s[1] + a_s[2]*y + a_s[3]*y**2)
ok(sp.expand(qA*(t - y) - (psiA - psiA.subs(t, y))) == 0, 'SystemA q_y = divided difference of psiA')

# ================= y-elimination =================
print('== Res_y'); sys.stdout.flush()
PG = sp.Poly(Gy, y); PP = sp.Poly(Py, y)
ok(PG.degree() == 2 and PP.degree() == 2, 'deg_y Gy = deg_y Py = 2')
a2_, a1_, a0_ = [PG.nth(2), PG.nth(1), PG.nth(0)]
b2_, b1_, b0_ = [PP.nth(2), PP.nth(1), PP.nth(0)]
Ry = sp.expand((a2_*b0_ - a0_*b2_)**2 - (a2_*b1_ - a1_*b2_)*(a1_*b0_ - a0_*b1_))
cRy, Q2mine = content_x(Ry)
Q2 = S(gj['Q2'])
ok(sp.expand(Q2mine - Q2) == 0 or sp.expand(Q2mine + Q2) == 0,
   f'Q2 = +-N_x(Res_y(Gy, Py)) (closed-form quadratic resultant); removed content {cRy}')
ok(harmless(cRy), 'content of Res_y harmless')
ok(sp.Poly(Q2, x).degree() == 18, 'deg_x Q2 = 18')
ok(sp.expand(S(gj['cQ2']) - 4*(nu + 7)) == 0, 'cQ2 = 4(nu+7)')
print(f'   [{time.time()-T0:.1f}s]'); sys.stdout.flush()
g3 = (nu, x, y)
Gyd = todict(Gy, g3); Pyd = todict(Py, g3)
Uyd = todict(S(gj['Uy']), g3); Vyd = todict(S(gj['Vy']), g3)
Q2d3 = todict(Q2, g3); cQ2d3 = todict(S(gj['cQ2']), g3)
lhs = dadd(dmul(Uyd, Gyd), dmul(Vyd, Pyd))
ok(dadd(lhs, dmul(cQ2d3, Q2d3), -1) == {}, f'G8: Uy Gy + Vy Py = cQ2 Q2  (Uy {dstats(Uyd)}, Vy {dstats(Vyd)}, Q2 {dstats(Q2d3)})')
ok(max(m[2] for m in Uyd) <= 1 and max(m[2] for m in Vyd) <= 1, 'G8: Uy, Vy have degree 1 in y')

# ================= x-elimination (R1) =================
print('== R1 x-elimination'); sys.stdout.flush()
g2 = (nu, x)
Q1d = todict(Q1, g2); Q2d = todict(Q2, g2)
R1j = json.load(open('p2e_bezout_R1.json'))['R1']
U1 = jdict(R1j['U'], 2); V1 = jdict(R1j['V'], 2); D1 = jdict(R1j['D'], 2)
Uf = jdict(R1j['Ufull'], 2); Vf = jdict(R1j['Vfull'], 2); Rf = jdict(R1j['R'], 2)
ok(dadd(dadd(dmul(U1, Q1d), dmul(V1, Q2d)), D1, -1) == {},
   f"G9: U' Q1 + V' Q2 = D_R1  (U' {dstats(U1)}, V' {dstats(V1)}, D {dstats(D1)})")
ok(dadd(dadd(dmul(Uf, Q1d), dmul(Vf, Q2d)), Rf, -1) == {}, f'R1 full: U Q1 + V Q2 = R  (U {dstats(Uf)}, V {dstats(Vf)})')
ok(all(m[1] == 0 for m in D1) and all(m[1] == 0 for m in Rf), 'D_R1 and R free of x')
print(f'   [{time.time()-T0:.1f}s]'); sys.stdout.flush()
bound, vals, good = res_x_check(Q1d, Q2d, Rf, 'R1')
ok(good, f'Appendix A (R1): stored R = Res_x(Q1, Q2) (Sylvester dets at {bound+1} integer nu > degree bound {bound})')
print(f'   [{time.time()-T0:.1f}s]'); sys.stdout.flush()
harmless_split(univ(Rf), 'R1: Res_x(Q1,Q2)', {'f': 6, 'g*': 2, 'P10': 1})
DR1 = univ(D1)
ok(sp.expand(DR1.as_expr() - 3522410053632*(nu+1)**4*(nu+2)**4*(nu+3)**2*(nu+8)**2*gs*f**6*P10) == 0,
   'G9: D_R1 = 3522410053632 (nu+1)^4 (nu+2)^4 (nu+3)^2 (nu+8)^2 g* f^6 P10')
# content g = R / D_R1 and U = g U', V = g V'
gq, gr = sp.div(univ(Rf), DR1)
ok(gr.is_zero, 'R1: D_R1 divides R')
gdict = {(i, 0): int(c_) for (i,), c_ in zip(gq.monoms(), gq.coeffs())}
ok(dadd(dmul(gdict, U1), Uf, -1) == {} and dadd(dmul(gdict, V1), Vf, -1) == {}, 'R1: U = g U\', V = g V\' (g = R/D_R1)')
harmless_split(gq, 'R1 removed content g', {'g*': 1})
ok(sp.expand(gq.as_expr() - 7778347050590857013787043149624901632*(nu+1)**8*(nu+2)**10*(nu+3)**4*(nu+5)**12
             * (nu+6)**28*(nu+7)**10*(nu+8)**8*gs) == 0, 'R1: g = blueprint 4.1 table value (contains g* once)')

# ================= R2 / R3 =================
for row, j in (('R2', 1), ('R3', 2)):
    print(f'== {row}'); sys.stdout.flush()
    G = gj[row]
    Uden = sp.prod([nu + l for l in range(j + 1, j + 7)])
    ok(sp.expand(Uden - S(G['Uden'])) == 0, f'{row}: Uden = (nu+{j+1})...(nu+{j+6})')
    # U_i = <(1-t)^i h>_nu = <h>_{nu+i};  UN_k = Uden * U_{j+k}
    UN = [sp.expand(sp.cancel(brN(h, j + k, 3) / sp.prod([nu + j + k + l for l in range(1, 5)]) * Uden)) for k in range(3)]
    ok(all(sp.expand(UN[k] - S(G['UN'][k])) == 0 for k in range(3)), f'{row}: UN_k = Uden <(1-t)^(j+k) h> = json UN')
    # cross-check (1-t)^i h directly
    ok(sp.cancel(brN((1 - t)**j * h, 0, 3 + j) / sp.prod([nu + l for l in range(1, 5 + j)]) - UN[0] / Uden) == 0,
       f'{row}: <(1-t)^{j} h>_nu = <h>_(nu+{j})')
    # SystemA row: Lmom(n+j') g = 0 with g = (t-y)h;  (n+j')! G_j' = (1-y)U_j' - U_{j'+1}
    for jj in (j, j + 1):
        Gjj = sp.cancel(brN((t - y) * h, jj, 4) / sp.prod([nu + jj + l for l in range(1, 6)]))
        Ujj = sp.cancel(brN(h, jj, 3) / sp.prod([nu + jj + l for l in range(1, 5)]))
        Ujj1 = sp.cancel(brN(h, jj + 1, 3) / sp.prod([nu + jj + 1 + l for l in range(1, 5)]))
        ok(sp.cancel(Gjj - ((1 - y) * Ujj - Ujj1)) == 0, f'{row}: <g>_(nu+{jj}) = (1-y) U_{jj} - U_{jj+1}')
    # G2': Res_x(UN_0, UN_1)
    Ud0 = todict(UN[0], g2); Ud1 = todict(UN[1], g2)
    bnd, vv, _ = res_x_check(Ud0, Ud1, None, '')
    # interpolate the resultant from values
    pts = list(range(-3 * bnd // 2, -3 * bnd // 2 + bnd + 1))
    RU = sp.factor(sp.interpolate(list(zip(pts, vv)), nu))
    ok(harmless(RU), f"G2': Res_x(UN_j, UN_(j+1)) = {RU} (harmless)")
    # with the nu-contents removed (blueprint's normalization)
    cu0, pu0 = content_x(UN[0]); cu1, pu1 = content_x(UN[1])
    RUp = sp.factor(sp.resultant(pu0, pu1, x))
    ok(harmless(cu0) and harmless(cu1) and sp.expand(RUp - 144*(nu + j + 1)*(nu + j + 4)) == 0,
       f"G2': contents {cu0}, {cu1}; Res_x(N_x(UN_j), N_x(UN_(j+1))) = {RUp} = 144(nu+{j+1})(nu+{j+4})")
    # Theta_j, psi(Y), Phi(x,Y)
    ThN = sp.expand(UN[0] * UN[2] - UN[1]**2)
    cTh, Thmine = content_x(ThN)
    Thj = S(G['Thj'])
    ok(sp.expand(Thmine - Thj) == 0 or sp.expand(Thmine + Thj) == 0, f'{row}: Thj = +-N_x(Theta_j), content {cTh}')
    ok(harmless(cTh), f'{row}: content of Theta_j harmless')
    # Y = (U_j - U_{j+1})/U_j: U_j^3 psiN(Y) = sum_i psiN_i (U_j - U_{j+1})^i U_j^(3-i)
    pc = [sp.Poly(psiN, t).nth(i) for i in range(4)]
    W = sp.expand(sum(pc[i] * (UN[0] - UN[1])**i * UN[0]**(3 - i) for i in range(4)))
    cW, Wmine = content_x(W)
    Vpsi = S(G['Vpsi'])
    ok(sp.expand(Wmine - Vpsi) == 0 or sp.expand(Wmine + Vpsi) == 0, f'{row}: Vpsi = +-N_x(U_j^3 psi(Y)), content {cW}')
    ok(harmless(cW), f'{row}: content of U_j^3 psi(Y) harmless')
    # Phi(x, Y) * U_j^2 ; Phi(x,y) = PhiN(nu,x,y) / harmless
    PPh = sp.Poly(PhiN, y)
    WP = sp.expand(sum(PPh.nth(i) * (UN[0] - UN[1])**i * UN[0]**(2 - i) for i in range(3)))
    cWP, WPmine = content_x(WP)
    Vphi = S(G['Vphi'])
    ok(sp.expand(WPmine - Vphi) == 0 or sp.expand(WPmine + Vphi) == 0, f'{row}: Vphi = +-N_x(U_j^2 Phi(x,Y)), content {cWP}')
    ok(harmless(cWP), f'{row}: content of U_j^2 Phi(x,Y) harmless')
    Thd = todict(Thj, g2); Vpd = todict(Vpsi, g2); Vfd = todict(Vphi, g2)
    Rj = json.load(open(f'p2e_bezout_{row}.json'))[row]
    # psi certificate
    for key, Bd in (('psi', Vpd), ('phi', Vfd)):
        if not isinstance(Rj.get(key), dict):
            print(f'     ({row} json {key}: {Rj.get(key)})')
            continue
        C = Rj[key]
        Ux = jdict(C['U'], 2); Vx = jdict(C['V'], 2); Dx = jdict(C['D'], 2)
        Ufx = jdict(C['Ufull'], 2); Vfx = jdict(C['Vfull'], 2); Rx = jdict(C['R'], 2)
        ok(dadd(dadd(dmul(Ux, Thd), dmul(Vx, Bd)), Dx, -1) == {},
           f"{row} {key}: U' Thj + V' V{key} = D  (U' {dstats(Ux)}, V' {dstats(Vx)}, D {dstats(Dx)})")
        ok(dadd(dadd(dmul(Ufx, Thd), dmul(Vfx, Bd)), Rx, -1) == {}, f'{row} {key}: full U Thj + V V{key} = R')
        bnd, vv, good = res_x_check(Thd, Bd, Rx, '')
        ok(good, f'{row} {key}: stored R = Res_x (Sylvester dets at {bnd+1} points)')
        gq, gr = sp.div(univ(Rx), univ(Dx))
        gd = {(i, 0): int(c_) for (i,), c_ in zip(gq.monoms(), gq.coeffs())}
        ok(gr.is_zero and dadd(dmul(gd, Ux), Ufx, -1) == {} and dadd(dmul(gd, Vx), Vfx, -1) == {},
           f'{row} {key}: U = g U\', V = g V\', R = g D with g = {sp.factor(gq.as_expr())}')
        print(f'     {row} {key}: removed cofactor content g harmless: {harmless(gq.as_expr())} '
              '(no nonvanishing needed: the reduced identity is verified directly)')
        exp_ = {('R2', 'psi'): {'f': 1, 'g*': 1}, ('R2', 'phi'): {'f': 1, 'g*': 1}, ('R3', 'psi'): {'g*': 2}}[(row, key)]
        harmless_split(univ(Rx), f'{row} R_{key} = Res_x(Thj, V{key})', exp_)
        harmless_split(univ(Dx), f'{row} reduced D ({key})', {k: (1 if (row, key) != ('R3', 'psi') else 1) for k in exp_}
                       if row == 'R2' else {'g*': 1})
        if key == 'psi':
            Dexp = {'R2': 497664*(nu+2)**6*(nu+3)**2*(nu+7)*f*gs, 'R3': 248832*(nu+1)*(nu+3)**6*(nu+4)*(nu+8)*gs}[row]
            ok(sp.expand(univ(Dx).as_expr() - Dexp) == 0, f'{row}: D_{j+1} = blueprint G3 value {Dexp}')
    if row == 'R3':
        # remark (2): Theta_2 divides U^2 Phi(x,Y)  => Res_x == 0
        PrT = sp.Poly(Thj, x); PrV = sp.Poly(Vphi, x)
        rem = sp.prem(PrV, PrT)
        ok(rem.is_zero, 'R3: N_x(Theta_2) divides N_x(Phi(x,Y)) (pseudo-remainder 0), so R_Phi == 0')
        bnd, vv, _ = res_x_check(Thd, Vfd, None, '')
        ok(all(v == 0 for v in vv), f'R3: Res_x(N_x(Theta_2), N_x(Phi(x,Y))) = 0 at {bnd+1} points (identically 0)')
        fl = sp.factor_list(Vphi, x)
        print('     R3 factor degrees in x of Vphi:', [sp.Poly(fa, x).degree() for fa, m in fl[1]])
        ok(len(sp.factor_list(Thj)[1]) == 1, 'R3: N_x(Theta_2) irreducible over Q')
    else:
        # remark (2), R2: gcd(R_psi, R_phi) and R_psi alone
        Rps = univ(jdict(Rj['psi']['R'], 2)); Rph = univ(jdict(Rj['phi']['R'], 2))
        gg = sp.gcd(Rps, Rph)
        harmless_split(gg, 'R2: gcd(R_psi, R_Phi)', {'f': 1, 'g*': 1})
    print(f'   [{time.time()-T0:.1f}s]'); sys.stdout.flush()

# ================= R4 =================
print('== R4'); sys.stdout.flush()
Pn1 = (nu+6)*(nu+7)*(nu+8)*x**3 - 12*(nu+6)*(nu+7)*x**2 + 36*(nu+6)*x - 24
cubP = (nu**3*x**3 + 21*nu**2*x**3 - 12*nu**2*x**2 + 146*nu*x**3 - 156*nu*x**2 + 36*nu*x + 336*x**3 - 504*x**2
        + 216*x - 24)
ok(sp.expand(Pn1 - cubP) == 0, 'G4: P_{nu+1}(x) = B85 cubP nu x (Lean def, RKBound/B85/Case0.lean)')
ok(sp.expand(psiN.subs(t, 1) - sp.prod([nu + l for l in range(1, 6)]) * Pn1) == 0,
   'G4: psiN(nu, x, 1) = (nu+1)...(nu+5) P_{nu+1}(x)')
ok(sp.expand(psiN.subs(t, 1) - S(gj['R4']['psi1'])) == 0, 'G4: json psi1 = psiN(t=1)')
QR4 = (nu+7)*(nu+8)*x**2 - 6*(nu+8)*x + 12
G3v = sp.cancel(brN((t - 1) * h, 3, 4) / sp.prod([nu + 3 + l for l in range(1, 6)]))
ok(sp.cancel(G3v + QR4 / ((nu+5)*(nu+6)*(nu+7)*(nu+8))) == 0, 'G4: <(t-1)h>_(nu+3) = -Q_R4/((nu+5)...(nu+8))')
# integration by parts (proof.tex): int (1-t)^(nu+4) h = (nu+4) int (1-t)^(nu+3) t^2 (t-x)^2/2
ok(sp.cancel(sp.cancel(brN(h, 4, 3) / sp.prod([nu + 4 + l for l in range(1, 5)]))
             - (nu + 4) * sp.cancel(brN(Jh, 3, 4) / sp.prod([nu + 3 + l for l in range(1, 6)]))) == 0,
   'proof.tex R4: <h>_(nu+4) = (nu+4) <Jh>_(nu+3)')
R4j = json.load(open('p2e_bezout_R4.json'))['R4']
U4 = jdict(R4j['U'], 2); V4 = jdict(R4j['V'], 2); D4 = jdict(R4j['D'], 2)
P4d = todict(Pn1, g2); Q4d = todict(QR4, g2)
ok(dadd(dadd(dmul(U4, P4d), dmul(V4, Q4d)), D4, -1) == {}, f'G4: U P_(nu+1) + V Q_R4 = D (U {dstats(U4)}, V {dstats(V4)})')
ok(sp.expand(univ(D4).as_expr() - 48*(nu+4)*(nu+5)**2) == 0, 'G4: D = 48 (nu+4)(nu+5)^2')
Uf4 = jdict(R4j['Ufull'], 2); Vf4 = jdict(R4j['Vfull'], 2); R4R = jdict(R4j['R'], 2)
ok(dadd(dadd(dmul(Uf4, P4d), dmul(Vf4, Q4d)), R4R, -1) == {}, 'R4 full certificate U P + V Q = R')
bnd, vv, good = res_x_check(P4d, Q4d, R4R, '')
ok(good, 'R4: stored R = Res_x(P_(nu+1), Q_R4)')
ok(harmless(univ(R4R).as_expr()), f'R4: R = {sp.factor(univ(R4R).as_expr())} harmless')

# ================= exceptional polynomials =================
print('== exceptional polynomials')
m = sp.Symbol('m')
ok(sp.expand(f - gs.subs(nu, nu - 1)) == 0, 'f(nu) = g*(nu-1)')
ok(sp.expand(f.subs(nu, m + 9) - (17*m**3 + 403*m**2 + 2504*m + 1344)) == 0, 'f(9+m) = 17m^3+403m^2+2504m+1344')
ok(sp.expand(gs.subs(nu, m + 8) - (17*m**3 + 403*m**2 + 2504*m + 1344)) == 0, 'g*(8+m) = same')
ok(sp.expand(e.subs(nu, m + 4) - (1019*m**3 + 13615*m**2 + 46977*m + 9621)) == 0, 'e(4+m) = 1019m^3+13615m^2+46977m+9621')
ok([f.subs(nu, i) for i in range(9)] == [-942, -1600, -2268, -2844, -3226, -3312, -3000, -2188, -774], 'f(0..8)')
ok([e.subs(nu, i) for i in range(4)] == [-25663, -36288, -38025, -24760], 'e(0..3)')
ok(f.subs(nu, 8) == -774 and f.subs(nu, 9) == 1344 and gs.subs(nu, 7) == -774 and gs.subs(nu, 8) == 1344
   and e.subs(nu, 3) == -24760 and e.subs(nu, 4) == 9621, 'Appendix A sign-change values')
ok(all(c_ > 0 for c_ in sp.Poly(P10, nu).coeffs()), 'P10 has positive coefficients')
for nm, F in (('f', f), ('g*', gs), ('e', e), ('P10', P10)):
    rr = [r_ for r_ in sp.Poly(F, nu).nroots(n=12) if abs(sp.im(r_)) < 1e-20]
    print(f'     real roots of {nm}: {rr}')

# ================= Lean arrays in the chain prototype =================
print('== Lean arrays (p2e_proto_R1_chain.lean)')
src = open('p2e_proto_R1_chain.lean').read()


def arr(name):
    mm = re.search(r'def ' + name + r' : P\d := (\[.*?\])\n', src)
    return ast.literal_eval(mm.group(1))


def from_P2(L):  # P2 = list over x of list over nu
    return {(i, jx): c_ for jx, row in enumerate(L) for i, c_ in enumerate(row) if c_ != 0}


def from_P3(L):
    return {(i, jx, jy): c_ for jy, P2_ in enumerate(L) for jx, row in enumerate(P2_) for i, c_ in enumerate(row) if c_ != 0}


ok(from_P3(arr('Gya')) == Gyd, 'Lean Gya = Gy')
ok(from_P3(arr('Pya')) == Pyd, 'Lean Pya = Py')
ok(from_P3(arr('Uya')) == Uyd and from_P3(arr('Vya')) == Vyd, 'Lean Uya, Vya = json Uy, Vy')
ok(from_P2(arr('Q1a')) == Q1d, 'Lean Q1a = Q1')
ok(from_P2(arr('Q2a')) == Q2d, 'Lean Q2a = Q2')
ok(from_P2(arr('cQ2a')) == todict(4*nu + 28, g2), 'Lean cQ2a = 4(nu+7)')
ok(from_P2(arr('Ua')) == U1 and from_P2(arr('Va')) == V1 and from_P2(arr('Da')) == D1, "Lean Ua, Va, Da = json U', V', D")
ok(arr('fA') == [-942, -619, -56, 17] and arr('gA') == [-1600, -680, -5, 17]
   and arr('P10A') == [int(sp.Poly(P10, nu).nth(i)) for i in range(11)], 'Lean fA, gA, P10A')
ok('[3522410053632] lin1) lin1) lin1) lin1) lin2) lin2) lin2) lin2) lin3) lin3) lin8) lin8) fA) fA) fA) fA) fA) fA) gA) P10A)'
   in src, 'Lean DfacA = 3522410053632 (n+1)^4 (n+2)^4 (n+3)^2 (n+8)^2 f^6 g* P10')

print(f'\nfailures: {len(FAIL)}   [{time.time()-T0:.1f}s]')
for m_ in FAIL:
    print('  ', m_)
