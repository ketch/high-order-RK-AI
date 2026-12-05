"""Independent checks (checker of p2b blueprint) of the scalar facts in Sections 5.4-5.6.

Methods differ from lean/scripts/p2b_*.py: moments are computed as exact beta integrals
(sympy integrate of polynomials times (1-t)^nu for nu = 0..12, and the Pochhammer form for symbolic nu),
the orthogonal cubic is computed by Gram-Schmidt, and the lem:hforms cases are solved by nullspaces.

Run: python3 check_p2b_scalar.py   (laptop, a few seconds)
"""
import sympy as sp
from fractions import Fraction
from math import factorial

t, x, nu, c = sp.symbols('t x nu c')
NPASS = 0
NFAIL = 0


def ok(name, cond):
    global NPASS, NFAIL
    if cond:
        NPASS += 1
        print('PASS', name)
    else:
        NFAIL += 1
        print('FAIL', name)


def catMom(n, k):  # Lean catMom, exact
    return sp.Rational(factorial(k), factorial(n + k + 1))


def Lmom(N, f):  # Lmom N f = sum_i coeff_i * catMom N i
    p = sp.Poly(sp.expand(f), t)
    return sum(cf * catMom(N, m[0]) for m, cf in zip(p.monoms(), p.coeffs()))


def beta_int(f, n):  # int_0^1 f (1-t)^n / n!  by direct integration (independent of catMom)
    return sp.integrate(sp.expand(f * (1 - t)**n), (t, 0, 1)) / factorial(n)


# 0. catMom equals the beta integral (sanity of the moment model)
ok('catMom = int t^k (1-t)^n/n!, n,k<=8',
   all(catMom(n, k) == beta_int(t**k, n) for n in range(9) for k in range(9)))

# 1. P_nu orthogonality (W3) and identification with the Gram-Schmidt cubic
def Pnu(n, y):
    return (n+5)*(n+6)*(n+7)*y**3 - 12*(n+5)*(n+6)*y**2 + 36*(n+5)*y - 24

allorth = True
allgs = True
for n in range(0, 13):
    # W3 in Lean form: sum_k Pc_k catMom n (k+1+i) = 0, i = 0,1,2
    Pc = sp.Poly(Pnu(n, t), t).all_coeffs()[::-1]
    for i in range(3):
        s = sum(Pc[k] * catMom(n, k + 1 + i) for k in range(4))
        allorth &= (s == 0)
    # Gram-Schmidt monic cubic for weight t(1-t)^n, via integrals
    a0, a1, a2 = sp.symbols('a0 a1 a2')
    q = t**3 + a2*t**2 + a1*t + a0
    sol = sp.solve([beta_int(t * t**i * q, n) for i in range(3)], [a0, a1, a2])
    qm = sp.expand(q.subs(sol))
    lead = (n+5)*(n+6)*(n+7)
    allgs &= sp.expand(lead * qm - Pnu(n, t)) == 0
ok('W3: sum_k Pc_k catMom n (k+1+i) = 0, i<3, n=0..12', allorth)
ok('P_nu = (nu+5)(nu+6)(nu+7) * monic orthogonal cubic for t(1-t)^nu, nu=0..12 (Gram-Schmidt)', allgs)

# symbolic nu: catMom(nu, m)/catMom(nu, 1) = m!/ ( 1 * (nu+3)(nu+4)...(nu+m+1) )
def cm_ratio(m):  # catMom nu m / catMom nu 1
    return sp.factorial(m) / sp.rf(nu + 3, m - 1) if m >= 1 else None

Pcs = [-24, 36*(nu+5), -12*(nu+5)*(nu+6), (nu+5)*(nu+6)*(nu+7)]
ok('W3 symbolic nu (Pochhammer form)',
   all(sp.simplify(sum(Pcs[k] * cm_ratio(k + 1 + i) for k in range(4))) == 0 for i in range(3)))

# 2. W6 identity and W7 identity (prop:weights (c), (d)(iii)), symbolic q, nu = 0..10
q0, q1, q2 = sp.symbols('q0 q1 q2')
good6 = True
good7 = True
for n in range(11):
    mom = lambda k, qs: sum(qs[i] * catMom(n, k + i) for i in range(len(qs)))
    g = [-x*q0, q0 - x*q1, q1]
    for i in range(3):
        lhs = sum(g[j] * catMom(n, 1 + i + j) for j in range(3))
        good6 &= sp.expand(lhs - (mom(i + 2, [q0, q1]) - x * mom(i + 1, [q0, q1]))) == 0
    # W7: if m_{k+1} = x^k m_1 (k<=3) then m_1 P(x) = sum_k Pc_k m_{k+1} = sum_i q_i sum_k Pc_k catMom(k+1+i) = 0
    qs = [q0, q1, q2]
    Pc = sp.Poly(Pnu(n, t), t).all_coeffs()[::-1]
    lhs = sum(Pc[k] * mom(k + 1, qs) for k in range(4))
    good7 &= sp.expand(lhs) == 0
ok('W6: sum_j g_j catMom(1+i+j) = m_{i+2} - x m_{i+1}, i<3, nu<=10', good6)
ok('W7: sum_k Pc_k m_{k+1} = 0 identically for deg q <= 2, nu<=10', good7)
# W7 also: under m_{k+1} = x^k m_1, sum_k Pc_k m_{k+1} = m_1 P(x)
m1s = sp.Symbol('m1')
ok('W7: sum_k Pc_k m1 x^k = m1 P_nu(x)',
   sp.expand(sum(Pcs[k] * m1s * x**k for k in range(4)) - m1s * Pnu(nu, x)) == 0)

# 3. Hankel nonsingularity used by W2 instances (prop:weights a,b,c,d): det[catMom nu (a+i+j)]_{i,j<=d}
inst = [(3, 2), (2, 2), (2, 3), (1, 3), (3, 1), (2, 1), (1, 2)]
ok('W2 Hankel dets nonzero for (a,d) in %s, nu=0..20' % inst,
   all(sp.Matrix(d + 1, d + 1, lambda i, j: catMom(n, a + i + j)).det() != 0 for (a, d) in inst for n in range(21)))

# 4. lem:hforms (W8): the three conditions, solved by nullspace in each case
al, be, ga = sp.symbols('alpha beta gamma')
h = al*t + be*t**2 + ga*t**3
Jh = sp.integrate(h, (t, 0, t))
def conds(m):  # m: dict k->m_k ; 'int r f' for f in T_4 is sum coeff_k m_k
    def I(f):
        p = sp.Poly(sp.expand(f), t)
        return sum(cf * m[mm[0]] for mm, cf in zip(p.monoms(), p.coeffs()))
    return [I(h), I(t*h), I(Jh)]
M1, M2, M3, M4 = sp.symbols('M1 M2 M3 M4', nonzero=True)
cases = {
    'H1 m3=m4=0,m2!=0 (m1 arbitrary)': ({1: M1, 2: M2, 3: 0, 4: 0}, lambda s: s[al] == 0 and s[be] == 0),
    'H2 m2=m3=m4=0,m1!=0': ({1: M1, 2: 0, 3: 0, 4: 0}, lambda s: s[al] == 0),
    'H3 m2=m3=0,m1m4!=0': ({1: M1, 2: 0, 3: 0, 4: M4}, lambda s: s[al] == 0 and s[ga] == 0),
    'H4 m1=m2=m3=0,m4!=0': ({1: 0, 2: 0, 3: 0, 4: M4}, lambda s: s[ga] == 0),
}
for name, (m, test) in cases.items():
    A = sp.Matrix([[sp.diff(e, v) for v in (al, be, ga)] for e in conds(m)])
    ns = A.nullspace()
    # general solution
    ks = sp.symbols('k0:%d' % len(ns))
    gen = sum((k * v for k, v in zip(ks, ns)), sp.zeros(3, 1))
    s = {al: sp.simplify(gen[0]), be: sp.simplify(gen[1]), ga: sp.simplify(gen[2])}
    # sparse forms as stated in proof.tex: H1: K t^3; H2: span{t^2,t^3}; H3: K t^2; H4: span{t,t^2}
    dims = {'H1': 1, 'H2': 2, 'H3': 1, 'H4': 2}[name[:2]]
    ok('hforms %s: solution space dim %d and form' % (name, dims), len(ns) == dims and test(s))
# H1 with m1 = 0 too (S = {2}) is covered by M1 symbolic nonzero; check m1 = 0 separately
A = sp.Matrix([[sp.diff(e, v) for v in (al, be, ga)] for e in conds({1: 0, 2: M2, 3: 0, 4: 0})])
ok('hforms H1 with m1 = 0: kernel = K t^3', A.nullspace() == [sp.Matrix([0, 0, 1])] or
   (len(A.nullspace()) == 1 and A.nullspace()[0][0] == 0 and A.nullspace()[0][1] == 0))
xx = sp.Symbol('xx', nonzero=True)
A = sp.Matrix([[sp.diff(e, v) for v in (al, be, ga)] for e in conds({k: M1 * xx**(k - 1) for k in (1, 2, 3, 4)})])
ns = A.nullspace()
ok('hforms H5: kernel is K * t(t-x)(t-x/2)', len(ns) == 1 and
   sp.simplify(sp.expand((ns[0][0]*t + ns[0][1]*t**2 + ns[0][2]*t**3) / ns[0][2]) - sp.expand(t*(t-xx)*(t-xx/2))) == 0)

# 5. lem:66(b) step 3: x0 mu_k + xA mu_{k+1}/(k+1) + xC mu_{k+1} = (x0 + xA/(N+1)) mu_k + (xC - xA/(N+1)) mu_{k+1}
x0, xA, xC = sp.symbols('x0 xA xC')
good = True
for N in range(12):
    for k in range(1, 8):
        mu = lambda j: catMom(N, j)
        lhs = x0*mu(k) + xA*mu(k+1)/(k+1) + xC*mu(k+1)
        rhs = (x0 + xA/sp.Integer(N+1))*mu(k) + (xC - xA/sp.Integer(N+1))*mu(k+1)
        good &= sp.expand(lhs - rhs) == 0
ok('lem:66(b) moment identity (qx), N<=11, k<=7', good)

# 6. eq:pair / eq:pairC in the Lmom form of parts c,d: Lmom n (J^j h) = Lmom (n+j) h and
#    Lmom n (J^j (t J^i h)) = Lmom(n+i+j) h - (n+j+1) Lmom(n+i+j+1) h ; generic h in T_4, n <= 6
hs = sp.symbols('h1:6')
hgen = sum(hs[i] * t**(i + 1) for i in range(5))
J = lambda f: sp.integrate(f, (t, 0, t))
def Jit(f, j):
    for _ in range(j):
        f = J(f)
    return sp.expand(f)
good1 = good2 = True
for n in range(7):
    for j in range(5):
        good1 &= sp.expand(Lmom(n, Jit(hgen, j)) - Lmom(n + j, hgen)) == 0
    for i in range(4):
        for j in range(4 - i):
            lhs = Lmom(n, Jit(t * Jit(hgen, i), j))
            rhs = Lmom(n + i + j, hgen) - (n + j + 1) * Lmom(n + i + j + 1, hgen)
            good2 &= sp.expand(lhs - rhs) == 0
ok('eq:pair bridge Lmom n (J^j h) = Lmom (n+j) h, n<=6, j<=4', good1)
ok('eq:pairC in Lmom form, n<=6, i+j<=3', good2)

# 7. Bridge needed by part d for T4(b): from (1-c)H_j = (n+j+1)H_{j+1}, j=0,1,2 (H_j = Lmom(n+j) h)
#    to Lmom n (X^i (X-c) h) = 0 for i < 3.  Express Lmom n (t^i g) as a combination of Lmom(n+j) g.
good = True
for n in range(8):
    # (1-c)H_j - (n+j+1)H_{j+1} = Lmom(n+j)((t-c)h)
    for j in range(3):
        g = sp.expand((t - c) * hgen)
        good &= sp.expand((1 - c)*Lmom(n + j, hgen) - (n + j + 1)*Lmom(n + j + 1, hgen) - Lmom(n + j, g)) == 0
    # Lmom n ((1-t)^j g) = (n+j)!/n! Lmom(n+j) g
    for j in range(3):
        g = sp.expand((t - c) * hgen)
        good &= sp.expand(Lmom(n, (1 - t)**j * g) - sp.Rational(factorial(n + j), factorial(n)) * Lmom(n + j, g)) == 0
ok('T4(b) bridge: recurrence <=> Lmom(n+j)((X-c)h)=0 and Lmom n ((1-X)^j g) = (n+j)!/n! Lmom(n+j) g', good)

# 8. E5: the branches lem:T4(e) and lem:T5(c) are empty. On a tail of m stages with a_{s,s-1} = 0 and
#    c = 1 on the first m-2 tail stages (the conclusion of T4(e)/T5(c)), A^{m-3} C v = A^{m-3} v on the tail,
#    so b^T A^{m-3} C v = H_{m-3}; eq:pairC (i = 0, j = m-3) says it equals H_{m-3} - (n+m-2) H_{m-2}.
for mm in (4, 5):
    cs = sp.symbols('c0:%d' % mm); vs = sp.symbols('v0:%d' % mm); bs = sp.symbols('b0:%d' % mm)
    Am = sp.zeros(mm, mm)
    for i in range(mm):
        for j in range(i):
            Am[i, j] = sp.Symbol('a%d%d' % (i, j))
    Am[mm - 1, mm - 2] = 0
    sub = {cs[i]: 1 for i in range(mm - 2)}
    vv = sp.Matrix(vs); bb = sp.Matrix(bs); Cm = sp.diag(*cs)
    lhs = (bb.T * Am**(mm - 3) * Cm * vv)[0].subs(sub)
    rhs = (bb.T * Am**(mm - 3) * vv)[0]
    ok('E5: m=%d, a_{s,s-1}=0, c=1 on first m-2 tail stages => b^T A^%d C v = b^T A^%d v' % (mm, mm - 3, mm - 3),
       sp.expand(lhs - rhs) == 0)

print('\n%d PASS, %d FAIL' % (NPASS, NFAIL))
