"""Independent check (part e checker) of thm:A Step 4 (sparse families) and the sparse
certificates in p2e_sparse_certs.json.  Own code: does not import p2e_*.py.

Method: moments are cleared by explicit products (nu+s+1)...(nu+s+N+1) and everything is a
polynomial identity in Z[nu, ...], expanded with sympy; resultants are computed as Sylvester
determinants (sympy Matrix.det with the bareiss method), not via cofactors.
"""
import json, sys
import sympy as sp

nu, x, y, t, c, r, s, a = sp.symbols('nu x y t c r s a')
a0, a1, a2, a3 = sp.symbols('a0 a1 a2 a3')
FAIL = []


def ok(cond, msg):
    print(('ok   ' if cond else 'FAIL ') + msg)
    if not cond:
        FAIL.append(msg)


def mom(k, p):
    """<t^k>_p = int t^k (1-t)^p = k!/((p+1)...(p+k+1)) as a rational function of p."""
    r_ = sp.factorial(k)
    for l in range(1, k + 2):
        r_ = r_ / (p + l)
    return r_


def br(F, p):
    """<F>_p for F polynomial in t (rational function result)."""
    P = sp.Poly(sp.expand(F), t)
    return sum(cf * mom(m[0], p) for m, cf in zip(P.monoms(), P.coeffs()))


def harmless(e, var=nu):
    """nonzero rational constant times product of (var + l), l >= 1 integer."""
    e = sp.factor(sp.together(e))
    if e == 0:
        return False
    num, den = sp.fraction(e)
    for part in (num, den):
        cst, facs = sp.factor_list(part, var)
        for f_, m_ in facs:
            P = sp.Poly(f_, var)
            if P.degree() != 1:
                return False
            l = P.nth(0) / P.nth(1)
            if not (l.is_integer and l >= 1):
                return False
    return True


f = 17*nu**3 - 56*nu**2 - 619*nu - 942
gs = 17*nu**3 - 5*nu**2 - 680*nu - 1600
e = 1019*nu**3 + 1387*nu**2 - 13031*nu - 25663

cj = json.load(open('p2e_sparse_certs.json'))
S = lambda z: sp.sympify(z, locals={'nu': nu, 'x': x, 't': t, 'a': a, 'y': y})

for d in (1, 2):
    print(f'===== d = {d}')
    k = sp.Rational(d + 3, d + 1)
    lcm = {1: 24, 2: 60}[d]
    # blueprint's P_d
    if d == 1:
        Pd = 24 - 36*(nu+5)*t + 12*(nu+5)*(nu+6)*t**2 - (nu+5)*(nu+6)*(nu+7)*t**3
    else:
        Pd = 60 - 60*(nu+6)*t + 15*(nu+6)*(nu+7)*t**2 - (nu+6)*(nu+7)*(nu+8)*t**3
    # Appendix A's pi_d
    rf = lambda z, i: sp.prod([z + m for m in range(i)])
    pid = sum((-1)**i * sp.binomial(3, i) * rf(d + nu + 4, i) / rf(d + 1, i) * t**i for i in range(4))
    ok(sp.expand(Pd - lcm*pid) == 0, f'P_{d} = {lcm} pi_{d} (Appendix A formula)')
    ok(sp.expand(Pd - S(cj[f'P{d}'])) == 0, f'P_{d} equals json P{d}')
    # orthogonality of P_d to P_2 for t^d (1-t)^nu: three vanishing moments
    for j in range(3):
        ok(sp.simplify(br(t**(d+j)*Pd, nu)) == 0, f'<t^(d+{j}) P_{d}> = 0')
    # SystemA MomNorm: family m4 (d=1): Lmom(X^j psi)=0 for j=1,2,3, =1 for j=4;
    # family m1 (d=2): =1 for j=1, 0 for j=2,3,4.  The vanishing ones are exactly <t^(d+j) psi>=0, j=0..2.
    vanish = [1, 2, 3] if d == 1 else [2, 3, 4]
    ok(vanish == [d + j for j in range(3)], f'MomNorm vanishing moments = t^(d+j), j=0..2')
    # S2: unique line: the 3x3 Hankel [<t^(d+j+i)>] (i, j = 0..2) is nonsingular
    H = sp.Matrix(3, 3, lambda j, i: mom(d + j + i, nu))
    dH = sp.factor(H.det())
    ok(harmless(dH), f'S2/S5 Hankel det [<t^(d+i+j)>]_(3x3) = {dH} harmless')
    # check the blueprint's S2 statement: D_d*(lc*a_i - a3*P_{d,i}) = sum_j lam_ij E_j with lam in Z[nu]
    psi = a0 + a1*t + a2*t**2 + a3*t**3
    E = []
    for j in range(3):
        N = d + j + 3
        E.append(sp.expand(sp.cancel(br(t**(d+j)*psi, nu) * sp.prod([nu + l for l in range(1, N + 2)]))))
    if d == 1:
        E0bp = (nu**3*a0 + 12*nu**2*a0 + 2*nu**2*a1 + 47*nu*a0 + 18*nu*a1 + 6*nu*a2 + 60*a0 + 40*a1
                + 30*a2 + 24*a3)
        ok(sp.expand(E[0] - E0bp) == 0, 'S1: blueprint E_0 (d=1) is <t psi> cleared by (nu+1)...(nu+5)')
    Dd = {1: 12*(nu+1)*(nu+2), 2: 48*(nu+1)*(nu+2)}[d]
    lc = sp.Poly(Pd, t).nth(3)
    ok(sp.expand(lc + (nu+d+4)*(nu+d+5)*(nu+d+6)) == 0, f'lc_{d} = -(nu+{d+4})(nu+{d+5})(nu+{d+6})')
    lam = sp.symbols('l0:9')
    allpoly = True
    for i in range(3):
        target = Dd * (lc * [a0, a1, a2][i] - a3 * sp.Poly(Pd, t).nth(i))
        # solve for lambda_ij in Q(nu): coefficients of a0..a3 must match
        Ls = sp.symbols('L0:3')
        expr = sp.expand(sum(Ls[j]*E[j] for j in range(3)) - target)
        eqs = [sp.Poly(expr, a0, a1, a2, a3).coeff_monomial(m) for m in (a0, a1, a2, a3)]
        sol = sp.solve(eqs, Ls, dict=True)
        if len(sol) != 1:
            allpoly = False; continue
        for L in Ls:
            v = sp.factor(sol[0][L])
            if not sp.fraction(sp.together(v))[1].is_number or not v.is_polynomial(nu):
                allpoly = False
            if sp.Poly(v, nu).degree() > 4:
                allpoly = False
    ok(allpoly, f'S2: lambda_ij exist in Z[nu]/Q[nu], degree <= 4, with D_{d} = {Dd}')
    # S4: P_d(0), P_d(1)
    ok(Pd.subs(t, 0) == lcm, f'P_{d}(nu,0) = {lcm}')
    ok(sp.expand(Pd.subs(t, 1) + (nu+1)*(nu+2)*(nu+3)) == 0, f'P_{d}(nu,1) = -(nu+1)(nu+2)(nu+3)')
    # S6, S7: divided difference and F(y)
    h = t**d*(t - x)
    J = lambda F: sp.integrate(sp.expand(F), (t, 0, t))
    J2h = J(J(h))
    Fd = sp.cancel(J2h / t**d)
    ok(sp.expand(Fd - t**2/(d+2)*(t/(d+3) - x/(d+1))) == 0, f'S7: J^2h/t^d = t^2/(d+2)(t/(d+3)-x/(d+1))')
    Fy = Fd.subs(t, y)
    target = {1: -y**2*(2*x - y)/12, 2: -y**2*(5*x - 3*y)/60}[d]
    ok(sp.expand(Fy - target) == 0, f'S7: F(y) = {target}')
    ok(sp.solve(sp.expand(Fy/y**2), y) == [k*x], f'S7: F(y)=0, y!=0 => y = {k} x')
    # S6: q F - F(y) q = (psi - psi(y)) D_F with D_F = (F - F(y))/(t-y) in P_2
    q = a3*t**2 + (a2 + a3*y)*t + (a1 + a2*y + a3*y**2)
    ok(sp.expand(q*(t - y) - (psi - psi.subs(t, y))) == 0, 'q_y (SystemA) is the divided difference of psi')
    Fg = sp.Function('F')
    F0, F1, F2, F3 = sp.symbols('F0:4')
    FF = F0 + F1*t + F2*t**2 + F3*t**3
    DF = sp.cancel((FF - FF.subs(t, y)) / (t - y))
    ok(sp.Poly(DF, t).degree() <= 2 and sp.expand(q*FF - FF.subs(t, y)*q - (psi - psi.subs(t, y))*DF) == 0,
       'S6: q F - F(y) q = (psi - psi(y)) D_F, deg D_F <= 2 (needs psi(y)=0, as in SystemA)')
    # SystemA overlap = <q J^2h>_nu = int q F t^d (1-t)^nu : identity of integrands
    ok(sp.expand(q*J2h - q*Fd*t**d) == 0, 'overlap integrand q J^2h = q F t^d')

    # S8: rows R2/R3. G_j = Lmom(n+j) g, g = (t-y)h; with a = n+j: <g>_a = <g>_(a+1) = 0, y = k x
    g = sp.expand((t - y)*h).subs(y, k*x)
    Ea = [sp.factor(br(g, a)), sp.factor(br(g, a + 1))]
    Ejs = [S(z) for z in cj[f'R23_d{d}']['E']]
    for i in range(2):
        ratio = sp.factor(sp.cancel(Ea[i] / Ejs[i]))
        ok(harmless(sp.together(ratio).subs(a, nu)) and not ratio.has(x),
           f"S8: json E'_{i} = <g>_(a+{i}) * ({ratio})^-1 [harmless in a]")
    U = S(cj[f'R23_d{d}']['U']); V = S(cj[f'R23_d{d}']['V']); rr = S(cj[f'R23_d{d}']['r'])
    ok(sp.expand(U*Ejs[0] + V*Ejs[1] - rr) == 0, f"S8: U E'_0 + V E'_1 = {sp.factor(rr)}")
    ok(sp.factor(rr) == {1: 6*(a+1)**2, 2: 144*(a+1)**2}[d], 'S8: r = blueprint value')
    Ub = {1: a**4*x+15*a**3*x-a**3+79*a**2*x-13*a**2+165*a*x-47*a+100*x-35,
          2: 5*a**4*x+90*a**3*x-9*a**3+565*a**2*x-132*a**2+1380*a*x-537*a+900*x-414}[d]
    Vb = {1: -a**3*x-12*a**2*x+a**2-47*a*x+13*a-60*x+36,
          2: -5*a**3*x-75*a**2*x+9*a**2-370*a*x+129*a-600*x+420}[d]
    ok(sp.expand(U - Ub) == 0 and sp.expand(V - Vb) == 0, 'S8: U, V in blueprint text = json')
    # S8 for a = n+1, n+2: a+1 = n+2, n+3 harmless. Also check proof.tex's Sigma/Pi
    Sig = 2*(d+2)/(d+a+4); Pi = sp.Rational((d+1)*(d+2))/((d+a+3)*(d+a+4))
    Q = sp.expand(t**2 - Sig*t + Pi)
    ok(sp.simplify(br(t**d*Q, a)) == 0 and sp.simplify(br(t**d*Q, a+1)) == 0,
       'Step 4 (R2/R3): proof.tex Sigma, Pi give the monic orthogonal quadratic')
    ok(sp.solve(sp.expand((d+a+3)*(d+3) - (d+2)*(d+a+4)), a) == [-1], 'Step 4: a = -1')

    # S9: (t-c)(t-r)(t-s) orthogonal to P_2 for mu_d  ==> P_d(r) = 0
    cub = sp.expand((t - c)*(t - r)*(t - s))
    E2 = [sp.expand(sp.cancel(br(t**(d+j)*cub, nu) * sp.prod([nu + l for l in range(1, d+j+5)])))
          for j in range(3)]
    s1, s2, s3 = sp.symbols('s1 s2 s3')
    Ejson = [S(z).subs({sp.Symbol('s1'): c+r+s, sp.Symbol('s2'): c*r+c*s+r*s, sp.Symbol('s3'): c*r*s})
             for z in cj[f'R1_d{d}']['E']]
    for j in range(3):
        ratio = sp.factor(sp.cancel(E2[j] / Ejson[j]))
        ok(harmless(ratio), f"S9: json E''_{j} vs own cleared <t^(d+{j}) (t-c)(t-r)(t-s)>: ratio {ratio}")
    lamj = [S(z).subs(x, r) for z in cj[f'R1_d{d}']['lam']]
    DD = S(cj[f'R1_d{d}']['D'])
    lhs = sp.expand(sum(lamj[j]*Ejson[j] for j in range(3)))
    ok(sp.expand(lhs - DD*Pd.subs(t, r)) == 0, f"S9: sum lam_j E''_j = D P_{d}(nu, r), D = {sp.factor(DD)}")
    ok(sp.expand(DD - Dd) == 0, 'S9: D equals D_d of S2')
    ok(all(sp.Poly(l_, nu, r).degree(nu) <= 4 and sp.Poly(l_, nu, r).degree(r) <= 2 for l_ in lamj),
       'S9: lambda degree (4,2)')

    # S10 / Appendix A: Res_t(pi_d(t), pi_d(k t)) via Sylvester determinant
    def sylv(A, B, v):
        PA, PB = sp.Poly(A, v), sp.Poly(B, v)
        m, n_ = PA.degree(), PB.degree()
        ca, cb = PA.all_coeffs(), PB.all_coeffs()
        M = sp.zeros(m + n_, m + n_)
        for i in range(n_):
            for j, cf in enumerate(ca):
                M[i, i + j] = cf
        for i in range(m):
            for j, cf in enumerate(cb):
                M[n_ + i, i + j] = cf
        return sp.factor(M.det(method='bareiss'))
    Rpi = sylv(pid, pid.subs(t, k*t), t)
    disp = {1: -(nu+5)**3*(nu+6)**2*(nu+7)*f/13824, 2: -(nu+6)**3*(nu+7)**2*(nu+8)*e/132860250}[d]
    ok(sp.simplify(Rpi - disp) == 0, f'Appendix A: Res_t(pi_{d}(t), pi_{d}(kt)) = displayed value (got {Rpi})')
    A_ = S(cj[f'res_d{d}']['A']); B_ = S(cj[f'res_d{d}']['B'])
    ok(sp.expand(A_ - Pd) == 0 and sp.expand(B_ - (d+1)**3*Pd.subs(t, k*t)) == 0,
       f"S10: json A = P_{d}(t), B = (d+1)^3 P_{d}(k t)")
    U_ = S(cj[f'res_d{d}']['U']); V_ = S(cj[f'res_d{d}']['V']); r_ = S(cj[f'res_d{d}']['r'])
    ok(sp.expand(U_*A_ + V_*B_ - r_) == 0, f'S10: U A + V B = {sp.factor(r_)}')
    ok(sp.expand(r_ - {1: 192*f, 2: 960*e}[d]) == 0, 'S10: r = 192 f (d=1), 960 e (d=2)')
    ok(len(sp.Poly(U_, nu, t).terms()) == 15 and len(sp.Poly(V_, nu, t).terms()) == 15
       and sp.Poly(U_, nu, t).degree(nu) == 5 and sp.Poly(U_, nu, t).degree(t) == 2,
       'S10: U, V have 15 terms, degree (5,2)')
    # S11 logic: P_d(x) = 0 (S9 with r = x) and P_d(y) = P_d(kx) = 0 (S4, S7)  => U P_d(x) + V B(x) = r
    # rem:79: (t - c6)(t - x)(t - x/2) with d = 1: roots x/2 and x, ratio 2 = k_1: same certificate at t = x/2.
    if d == 1:
        ok(k == 2, 'rem:79: ratio 2 = k_1, so S10 (d=1) applies with r = x/2')

print('\nfailures:', len(FAIL))
for m in FAIL:
    print('  ', m)
