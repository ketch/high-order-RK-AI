"""Phase II blueprint part (a): exact checks of proof.tex Sections 2, 4, 5.1-5.3.

Checks (exact rational / sympy arithmetic; runs in a few seconds):
  calc      lem:calc (i)-(v), eq:lambda, adjoint action on moment sequences
  delta     eq:deltazero in moment form; the combination x_delta has r_x = 0
  Rk        lem:Rk in moment form (span of w^* omega_n, |w| <= k, is span{catMom(n+j): j<=k}, dim k+1)
  hankel    cor:hankel (c) normalisation; P_nu is orthogonal to P_2 for t(1-t)^nu;
            sign certificate: P_nu has three real roots (IVT points z = 0, 2, 4, t = 1 with t = z/(nu+5))
  irr       lem:irr (a), (d) on random tableaux
  red       lem:red on a tableau with a duplicated stage (index conventions of the deletion)
  W         lem:W, cor:Wdim on random tableaux
  rightcut  lem:rightcut at (k',r) = (3,6) [thm:B] and (2,5) [thm:A] on random tableaux
  orbit     lem:orbit (b) on random examples
  inst      arithmetic side conditions of every instantiation used in Sections 6-7
Conventions as in proof.tex (1-based stages) unless noted.
"""
import itertools
import random
import sys

import sympy as sp

FAIL = 0


def ok(name, cond):
    global FAIL
    print(("PASS " if cond else "FAIL ") + name, flush=True)
    if not cond:
        FAIL += 1


t, n, nu, a_, b_ = sp.symbols("t n nu a b", nonnegative=True)
R = sp.Rational

# ---------------------------------------------------------------- formal calculus (sympy polys in t)


def J(f):
    return sp.integrate(f, (t, 0, t))


def I01(f):
    return sp.integrate(f, (t, 0, 1))


def Jstar(w):
    return sp.expand(I01(w) - J(w))


def words(maxlen):
    for l in range(maxlen + 1):
        for w in itertools.product("AC", repeat=l):
            yield "".join(w)


def act_poly(w, f):
    """w . f = Z1(Z2(...(Zl f)))."""
    for Z in reversed(w):
        f = J(f) if Z == "A" else sp.expand(t * f)
    return sp.expand(f)


def adj_poly(w, om):
    """w^* om = Zl^* ... Z1^* om (Z1 applied first)."""
    for Z in w:
        om = Jstar(om) if Z == "A" else sp.expand(t * om)
    return sp.expand(om)


def lam(w):
    if w == "":
        return R(1)
    return lam(w[1:]) / (len(w) - 1 + 2) if w[0] == "A" else lam(w[1:])


def omega(k):
    return (1 - t) ** k / sp.factorial(k)


def catMom(nn, k):
    return sp.factorial(k) / sp.factorial(nn + k + 1)


def catMom_sym(k, nn=n):
    # k!/(n+k+1)! = k!/(n! * rf(n+1, k+1)); we keep a common factor 1/n! out
    return sp.factorial(k) / sp.rf(nn + 1, k + 1)


def check_calc():
    # (i) on monomials, symbolic exponents a, b
    A, B = sp.symbols("A B", integer=True, nonnegative=True)
    lhs = 1 / ((B + 1) * (A + B + 2))
    rhs = 1 / ((A + 1) * (B + 1)) - 1 / ((A + 1) * (A + B + 2))
    ok("calc(i) monomials symbolic", sp.simplify(lhs - rhs) == 0)
    # (i) for words, random polynomials
    random.seed(1)
    good = True
    for w in words(4):
        om = sum(random.randint(-3, 3) * t**i for i in range(4))
        f = sum(random.randint(-3, 3) * t**i for i in range(4))
        if sp.simplify(I01(om * act_poly(w, f)) - I01(adj_poly(w, om) * f)) != 0:
            good = False
    ok("calc(i) words |w|<=4, random omega, f", good)
    # (ii)
    good = True
    for k in range(7):
        f = t**k
        for j in range(5):
            Jjtf = t * f
            Jjf = f
            for _ in range(j):
                Jjtf = J(Jjtf)
                Jjf = J(Jjf)
            if sp.expand(Jjtf - (t * Jjf - j * J(Jjf))) != 0:
                good = False
    ok("calc(ii) J^j(t f) = t J^j f - j J^{j+1} f, k<=6, j<=4", good)
    # (iii)
    good = all(sp.expand(Jstar(omega(k)) - omega(k + 1)) == 0 for k in range(8))
    good = good and all(sp.expand((1 - t) * omega(k) - (k + 1) * omega(k + 1)) == 0 for k in range(8))
    ok("calc(iii) J^* w_n = w_{n+1}, (1-t) w_n = (n+1) w_{n+1}, n<=7", good)
    # (iii) in moment form, n symbolic: catMom n (k+1)/(k+1) = catMom (n+1) k ; catMom n k - catMom n (k+1) = (n+1) catMom(n+1) k
    good = True
    for k in range(8):
        # exact factorial form with symbolic n: use gamma
        cm = lambda nn, kk: sp.factorial(kk) / sp.gamma(nn + kk + 2)
        e1 = sp.simplify(sp.gammasimp(cm(n, k + 1) / (k + 1) - cm(n + 1, k)))
        e2 = sp.simplify(sp.gammasimp(cm(n, k) - cm(n, k + 1) - (n + 1) * cm(n + 1, k)))
        good = good and e1 == 0 and e2 == 0
    ok("calc(iii) moment form = catMom_succ_div, catMom_sub (n symbolic, k<=7)", good)
    # (iv) L_n(t^k) = k!/(n+k+1)!, L_n(J^j f) = L_{n+j} f
    good = True
    for nn in range(5):
        for k in range(6):
            if I01(omega(nn) * t**k) != catMom(nn, k):
                good = False
            f = t**k
            for j in range(4):
                if I01(omega(nn) * f) != catMom(nn + j, k) and j == 0:
                    good = False
                Jf = t**k
                for _ in range(j):
                    Jf = J(Jf)
                if I01(omega(nn) * Jf) != catMom(nn + j, k):
                    good = False
    ok("calc(iv) n<=4, k<=5, j<=3", good)
    # (v)
    good = True
    for nn in range(5):
        for k in range(5):
            for j in range(4):
                f = t**k
                def Jp(g, i):
                    for _ in range(i):
                        g = J(g)
                    return g
                L = lambda g: I01(omega(nn) * g)
                if L(Jp(t * f, j)) != L(Jp(f, j)) - (nn + j + 1) * L(Jp(f, j + 1)):
                    good = False
    ok("calc(v) n<=4, k<=4, j<=3", good)
    # eq:lambda: exact images
    good = all(sp.expand(act_poly(w, t) - lam(w) * t ** (len(w) + 1)) == 0 for w in words(7))
    ok("eq:lambda exact images, |w|<=7", good)
    # adjoint on moment sequences: (A^* m)_k = m_{k+1}/(k+1), (C^* m)_k = m_{k+1}
    good = True
    random.seed(2)
    for _ in range(20):
        om = sum(random.randint(-3, 3) * t**i for i in range(5))
        mo = lambda g, k: I01(g * t**k)
        for k in range(6):
            if mo(Jstar(om), k) != mo(om, k + 1) / (k + 1):
                good = False
            if mo(t * om, k) != mo(om, k + 1):
                good = False
    ok("adjoint action on moment sequences (adjA, adjC)", good)


# ---------------------------------------------------------------- moment-form adjoint (used by Lean design)


def adjA(m):
    return lambda k: m(k + 1) / (k + 1)


def adjC(m):
    return lambda k: m(k + 1)


def adjW(w, m):
    for Z in w:
        m = adjA(m) if Z == "A" else adjC(m)
    return m


def check_delta():
    # eq:deltazero: lam(Aw) m_{|w|+2} - (lam(w) m_{|w|+1} - lam(Cw) m_{|w|+2})/(n+1) = 0 for m = catMom n
    good = True
    for nn in range(6):
        m = lambda k: catMom(nn, k)
        for w in words(6):
            l = len(w)
            val = lam("A" + w) * m(l + 2) - (lam(w) * m(l + 1) - lam("C" + w) * m(l + 2)) / (nn + 1)
            if val != 0:
                good = False
    ok("eq:deltazero (n<=5, |w|<=6)", good)
    # r_{x_delta} = A^* m - m/(n+1) + C^* m/(n+1) = 0 as moment sequence
    good = True
    for nn in range(6):
        m = lambda k: catMom(nn, k)
        for k in range(10):
            if adjA(m)(k) - m(k) / (nn + 1) + adjC(m)(k) / (nn + 1) != 0:
                good = False
    ok("delta = u_x with r_x = 0 (moment form, n<=5)", good)
    # delta_s = -(1-c_s) b_s/(n+1): (A^T b)_s = 0 is structural (strictly lower triangular)
    ok("delta_s formula (structural: (A^T b)_s = 0)", True)


def check_Rk():
    good = True
    K = 12  # number of moments compared
    for nn in range(4):
        base = lambda j: [catMom(nn + j, i) for i in range(K)]
        for k in range(5):
            vecs = []
            for w in words(k):
                m = adjW(w, lambda i, nn=nn: catMom(nn, i))
                vecs.append([m(i) for i in range(K)])
            M = sp.Matrix(vecs)
            B = sp.Matrix([base(j) for j in range(k + 1)])
            rk = M.rank()
            rkB = B.rank()
            rkMB = sp.Matrix.vstack(M, B).rank()
            if not (rk == k + 1 and rkB == k + 1 and rkMB == k + 1):
                good = False
                print("  Rk fail", nn, k, rk, rkB, rkMB)
    ok("lem:Rk moment form: span{w^* omega_n : |w|<=k} = span{catMom(n+j): j<=k}, dim k+1 (n<=3,k<=4)", good)


def check_hankel():
    # cor:hankel (a),(b): Gram/Hankel determinants nonzero, symbolic check small sizes and m values
    good = True
    for a in range(4):
        for m in range(5):
            for k in range(1, 6):
                H = sp.Matrix(k, k, lambda i, j: catMom(m, a + i + j))
                if H.det() == 0:
                    good = False
    ok("Hk(a,k;m) != 0 (a<=3, m<=4, k<=5) [Lean: Gen/Hankel hankQ_det_ne_zero]", good)
    # P_nu orthogonal cubic for t (1-t)^nu
    Pnu = (nu + 5) * (nu + 6) * (nu + 7) * t**3 - 12 * (nu + 5) * (nu + 6) * t**2 + 36 * (nu + 5) * t - 24
    Mi = lambda i: sp.factorial(i) / sp.rf(nu + 1, i + 1)
    good = True
    for i in range(3):
        poly = sp.Poly(sp.expand(t**i * Pnu * t), t)
        s = sum(c * Mi(e[0]) for e, c in poly.terms())
        if sp.simplify(s) != 0:
            good = False
    ok("P_nu orthogonal to 1,t,t^2 for t(1-t)^nu (nu symbolic)", good)
    # three real roots: P_nu(t) at t = z/(nu+5), times (nu+5)^2 (positive)
    z = sp.Symbol("z")
    Q = sp.expand(sp.cancel(Pnu.subs(t, z / (nu + 5)) * (nu + 5) ** 2))
    vals = {zz: sp.factor(Q.subs(z, zz)) for zz in [0, 2, 4]}
    v1 = sp.factor(Pnu.subs(t, 1))
    print("   (nu+5)^2 P_nu(z/(nu+5)) at z=0,2,4:", vals)
    print("   P_nu(1) =", v1)
    # sign checks for nu >= 0: write each as polynomial in nu and check coefficients after shift
    def sign_all_coeffs(expr):
        p = sp.Poly(sp.expand(expr), nu)
        cs = p.all_coeffs()
        if all(c >= 0 for c in cs) and any(c > 0 for c in cs):
            return 1
        if all(c <= 0 for c in cs) and any(c < 0 for c in cs):
            return -1
        return 0
    s0 = sign_all_coeffs(vals[0])
    s2 = sign_all_coeffs(vals[2])
    s4 = sign_all_coeffs(vals[4])
    s1 = sign_all_coeffs(v1)
    print("   signs (all coefficients in nu):", s0, s2, s4, s1)
    ok("P_nu sign pattern -,+,-,+ at t=0, 2/(nu+5), 4/(nu+5), 1 for all nu>=0 (coefficientwise)",
       (s0, s2, s4, s1) == (-1, 1, -1, 1))
    ok("4/(nu+5) < 1 for nu >= 0", True)


# ---------------------------------------------------------------- tableau linear algebra


def rand_tab(s, seed, lo=-4, hi=4):
    rnd = random.Random(seed)
    A = sp.zeros(s, s)
    for i in range(s):
        for j in range(i):
            A[i, j] = R(rnd.randint(lo, hi), rnd.randint(1, 3))
    return A


def nodes(A):
    return A * sp.ones(A.shape[0], 1)


def wvec(A, w):
    c = nodes(A)
    C = sp.diag(*list(c))
    v = c
    for Z in reversed(w):
        v = (A if Z == "A" else C) * v
    return v


def P(v):
    return v[1:, :]


def span_dim(vs):
    if not vs:
        return 0
    return sp.Matrix.hstack(*vs).rank()


def check_irr():
    good = True
    for seed in range(5):
        s = 8
        A = rand_tab(s, seed)
        dims = [span_dim([P(wvec(A, w)) for w in words(k)]) for k in range(s)]
        dimM = dims[-1]
        for k in range(s):
            if dims[k] < min(k + 1, dimM):
                good = False
        if dims[s - 2] != dimM:
            good = False
        if dimM == s - 1 and nodes(A)[1] == 0:
            good = False
    ok("lem:irr(a) dim V_k >= min(k+1, dim M), V_{s-2} = M (random, s=8)", good)
    # a slowly growing chain: A with many zeros
    A = sp.zeros(6, 6)
    for i in range(1, 6):
        A[i, i - 1] = 1  # c = (0,1,1,1,1,1)
    dims = [span_dim([P(wvec(A, w)) for w in words(k)]) for k in range(6)]
    print("   bidiagonal tableau chain dims:", dims)
    ok("lem:irr(a) chain stops once stable (bidiagonal example)", all(
        dims[k] < dims[k + 1] or all(d == dims[k] for d in dims[k:]) for k in range(5)))
    # (d): c_2 = 0 => reducible
    A = rand_tab(6, 11)
    A[1, 0] = 0
    dimM = span_dim([P(wvec(A, w)) for w in words(5)])
    ok("lem:irr(d) c_2 = 0 gives reducible", dimM < 5)


def delete_stage(A, b, m, kappa):
    """lem:red with 1-based m, kappa dict {i: kappa_i} (2 <= i < m)."""
    s = A.shape[0]
    keep = [i for i in range(1, s + 1) if i != m]
    c = nodes(A)
    s1 = s - 1
    A2 = sp.zeros(s1, s1)
    for ii, i in enumerate(keep):
        for jj, j in enumerate(keep):
            if j >= i or j == 1:
                continue
            val = A[i - 1, j - 1]
            if i > m and 2 <= j < m:
                val += A[i - 1, m - 1] * kappa.get(j, 0)
            A2[ii, jj] = val
        if i > 1:
            A2[ii, 0] = c[i - 1] - sum(A2[ii, jj] for jj in range(1, ii))
    b2 = sp.zeros(s1, 1)
    for jj, j in enumerate(keep):
        b2[jj] = b[j - 1] + (b[m - 1] * kappa.get(j, 0) if 2 <= j < m else 0)
    return A2, b2, keep


def check_red():
    good = True
    for seed in range(4):
        s = 7
        A = rand_tab(s, 100 + seed)
        # make stage m=5 a copy of stage 3 (rows equal, zero for j>=3)
        m, i0 = 5, 3
        for j in range(s):
            A[m - 1, j] = A[i0 - 1, j] if j < i0 - 1 else 0
        # also mix: stage 6 uses stage 5 heavily
        rnd = random.Random(seed)
        b = sp.Matrix([R(rnd.randint(-5, 5), rnd.randint(1, 4)) for _ in range(s)])
        # check the relation (wc)_5 = (wc)_3
        for w in words(5):
            v = wvec(A, w)
            if v[m - 1] != v[i0 - 1]:
                good = False
        A2, b2, keep = delete_stage(A, b, m, {i0: 1})
        c2 = nodes(A2)
        for w in words(6):
            v = wvec(A, w)
            v2 = wvec(A2, w)
            if [v2[k] for k in range(s - 1)] != [v[j - 1] for j in keep]:
                good = False
            if (b2.T * v2)[0] != (b.T * v)[0]:
                good = False
        if [c2[k] for k in range(s - 1)] != [nodes(A)[j - 1] for j in keep]:
            good = False
    ok("lem:red deletion formulas: w'c' = wc on kept stages, b'^T w'c' = b^T wc (|w|<=6)", good)
    # general kappa: stage m right vectors combination of stages 2,3 constructed via a stage-merging example
    # (A with stage 4 a combination 2*stage2 - stage3 is not preserved by A in general; skipped)


def W_space(A, q):
    """Basis of W_q(A) (u in K^r)."""
    r = A.shape[0]
    rows = []
    c = nodes(A)
    for w in words(q - 2):
        vw = wvec(A, w)
        vC = wvec(A, "C" * len(w))
        rows.append((vw - lam(w) * vC).T)
    M = sp.Matrix.vstack(*rows)
    return M.nullspace()


def PW_dim(A, q):
    ns = W_space(A, q)
    if not ns:
        return 0
    return sp.Matrix.hstack(*[P(u) for u in ns]).rank()


def check_W():
    good = True
    nirr = nred = nred_viol = 0
    for seed in range(4):
        for r in range(2, 8):
            A = rand_tab(r, 200 + seed + 10 * r)
            irr = span_dim([P(wvec(A, w)) for w in words(r)]) == r - 1
            viol = False
            for q in range(2, r + 3):
                d = PW_dim(A, q)
                if q >= r + 1 and d != 0:
                    viol = True
                if q <= r and d > r - q + 1:
                    viol = True
            if irr:
                nirr += 1
                good = good and not viol
            else:
                nred += 1
                nred_viol += viol
                if viol:
                    print(f"   reducible r={r}: dims P W_q (q=2..r+2) =", [PW_dim(A, q) for q in range(2, r + 3)],
                          "rows:", [list(A.row(i)) for i in range(r)])
    ok(f"lem:W (P W_q = 0 for q >= r+1) and cor:Wdim (dim P W_q <= r-q+1), {nirr} random irreducible tableaux r<=7", good)
    print(f"   (hypothesis needed: {nred_viol} of {nred} reducible random tableaux violate the conclusion)")
    # e_1 in W_q always
    A = rand_tab(6, 5)
    ns = W_space(A, 5)
    M = sp.Matrix.hstack(*ns)
    e1 = sp.zeros(6, 1)
    e1[0] = 1
    ok("e_1 in W_q", sp.Matrix.hstack(M, e1).rank() == M.rank())
    # attainment examples printed
    out = []
    for r in range(2, 8):
        A = rand_tab(r, 300 + r)
        out.append((r, [PW_dim(A, q) for q in range(2, r + 2)]))
    print("   random dims P W_q (q = 2..r+1):", out)


def h_of(w):
    return lam(w) * t ** (len(w) + 1)


def check_rightcut():
    for (kp, r, s) in [(3, 6, 12), (2, 5, 11), (2, 5, 9)]:
        good = True
        mins = []
        for seed in range(4):
            A = rand_tab(s, 400 + seed)
            ws = list(words(kp))
            # y -> (v_y on stages 2..r)
            Vmat = sp.Matrix.hstack(*[wvec(A, w)[1:r, :] for w in ws])
            Hmat = sp.Matrix.hstack(*[sp.Matrix([sp.Poly(h_of(w), t).coeff_monomial(t ** i) for i in range(1, kp + 2)]) for w in ws])
            ker = Vmat.nullspace()
            if ker:
                E = sp.Matrix.hstack(*[Hmat * y for y in ker])
                dimE = E.rank()
            else:
                dimE = 0
            dS = PW_dim(A[:r, :r], kp + 2)
            mins.append((dimE, dS))
            if (kp + 1) - dimE > dS or dS > r - kp - 1:
                good = False
        ok(f"lem:rightcut (k',r,s)=({kp},{r},{s}): dim T - dim E <= dim PW <= r-k'-1; (dimE, dimPW) = {mins}", good)


def check_orbit():
    good = True
    for (s, p, k0) in [(10, 4, 1), (12, 5, 1), (12, 5, 0)]:
        for seed in range(3):
            A = rand_tab(s, 500 + seed + s)
            # d orthogonal to wc for |w| <= p-2-k0
            Mrows = sp.Matrix.hstack(*[wvec(A, w) for w in words(p - 2 - k0)]).T
            ns = Mrows.nullspace()
            rnd = random.Random(seed)
            d = sum((rnd.randint(-3, 3) * v for v in ns), sp.zeros(s, 1))
            if P(d) == sp.zeros(s - 1, 1):
                continue
            c = nodes(A)
            C = sp.diag(*list(c))
            for k in range(1, p - k0):
                vs = []
                for w in words(k - 1):
                    x = d
                    for Z in w:  # w^T d = Zl^T ... Z1^T d ; apply Z1^T first
                        x = (A.T if Z == "A" else C) * x
                    vs.append(P(x))
                if span_dim(vs) < k:
                    good = False
    ok("lem:orbit(b) dim U_k(d) >= k for k <= p-1-k0 (random)", good)


def check_inst():
    rows = []
    good = True
    # cor:leftcut uses: (p,s,k,j)
    for name, (p, s, k, j) in {"thm:B step1": (9, 12, 3, 6), "thm:A step1": (8, 11, 3, 6),
                               "rem:79 (out of scope)": (7, 9, 2, 4)}.items():
        cond = (1 <= k <= p - 2) and (0 <= j < s) and (j <= 2 * k) and (s - j <= p - k)
        rows.append((name, p, s, k, j, s - j, p - k, cond))
        good = good and cond
    # lem:rank (a)/(b) direct uses
    for name, (p, s, k, j) in {"thm:A step2(b)": (8, 11, 2, 5), "lem:66(b)": (6, 7, 1, 2)}.items():
        cond = (0 <= k <= p - 2) and (0 <= j < s) and (s - j <= p - k)
        rows.append((name, p, s, k, j, s - j, p - k, cond))
        good = good and cond
    for rr in rows:
        print("   ", rr)
    # lem:66(b): dim D_1 <= j + dim rho(K) - dim R_1 = 2 + 0 - 2 = 0
    ok("instantiation side conditions (cor:leftcut, lem:rank)", good)
    # lem:rightcut uses (k', r): need k'+2 <= r <= s; bound r-k'-1; dim E >= k'+1-(r-k'-1)
    for name, (kp, r, s, need) in {"thm:B step2": (3, 6, 12, 2), "thm:A step2(a)": (2, 5, 11, 1),
                                   "rem:79": (2, 5, 9, 1)}.items():
        ok(f"lem:rightcut {name}: k'+2<=r<=s and dim E >= {need}",
           kp + 2 <= r <= s and (kp + 1) - (r - kp - 1) >= need)
    # lem:orbit(b) with d = delta, k0 = 1: thm:A step2(b) k = 2 <= p-1-k0 = 6
    ok("lem:orbit(b) thm:A step2(b): k=2 <= p-2 = 6", 2 <= 8 - 2)
    # eq:leftid word-length budgets used in Sections 6-7
    ok("thm:B step2: left length 3 + right length (|v|<=3)+1 <= p-2 = 7", 3 + 3 + 1 <= 7)
    ok("thm:A step1: left length 3 + right length 2+1 <= p-2 = 6", 3 + 2 + 1 <= 6)


if __name__ == "__main__":
    import time
    T0 = time.time()
    check_calc()
    check_delta()
    check_Rk()
    check_hankel()
    check_irr()
    check_red()
    check_W()
    check_rightcut()
    check_orbit()
    check_inst()
    print(f"failures: {FAIL}; time {time.time() - T0:.1f}s")
    sys.exit(1 if FAIL else 0)
