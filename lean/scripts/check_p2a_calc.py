#!/usr/bin/env python3
"""Independent check of the formal-calculus part of lean/notes/p2a_tools_blueprint.md
(lem:calc, eq:lambda, eq:deltazero, D1 moment-sequence adjoints, polyMom identities, lem:Rk).

Method (different from p2a_checks.py): every identity is checked with sympy's actual polynomial
integration over Q (J f = int_0^t f, J^* w = int_0^1 w - J w), on random rational polynomials,
not with the moment formulas.  Output: one line per check, FAIL lines if any.
"""
import itertools, random
import sympy as sp

t = sp.symbols('t')
random.seed(20261204)
fails = 0

def chk(name, ok):
    global fails
    if not ok:
        fails += 1
        print("FAIL", name)

def J(f):  return sp.expand(sp.integrate(f, (t, 0, t)))
def I01(f): return sp.integrate(sp.expand(f), (t, 0, 1))
def Js(w): return sp.expand(I01(w) - J(w))
def rpoly(d): return sum(sp.Rational(random.randint(-9, 9), random.randint(1, 5)) * t**i for i in range(d + 1))
def om(n): return (1 - t)**n / sp.factorial(n)
def L(n, f): return I01(om(n) * f)

def act(w, f):          # w.f = Z1(Z2(...(Zl f)))
    for Z in reversed(w):
        f = J(f) if Z == 'A' else sp.expand(t * f)
    return f
def adj(w, o):          # w^* o = Zl^* ... Z1^* o  (Z1^* first)
    for Z in w:
        o = Js(o) if Z == 'A' else sp.expand(t * o)
    return o
def words(k):
    for l in range(k + 1):
        for w in itertools.product('AC', repeat=l):
            yield ''.join(w)

# eq:lambda against the Lean definition lam (A::w -> lam w/(|w|+2), C::w -> lam w)
def lam(w):
    if w == '': return sp.Integer(1)
    return lam(w[1:]) / (len(w) + 1) if w[0] == 'A' else lam(w[1:])
cnt = 0
for w in words(7):
    chk(f"lambda {w}", sp.expand(act(w, t) - lam(w) * t**(len(w) + 1)) == 0); cnt += 1
print(f"eq:lambda (sympy integration vs Lean recursion), |w|<=7: {cnt} words")

# lem:calc (i) on random polynomials, letters and words up to length 4
cnt = 0
for trial in range(4):
    o, f = rpoly(3), rpoly(3)
    chk("calc(i) A", sp.simplify(I01(o * J(f)) - I01(Js(o) * f)) == 0)
    for w in words(4):
        chk(f"calc(i) word {w}", sp.simplify(I01(o * act(w, f)) - I01(adj(w, o) * f)) == 0); cnt += 1
print(f"calc(i): {cnt} (omega,f,word) triples")

# lem:calc (ii)
for trial in range(4):
    f = rpoly(4)
    chk("calc(ii)", sp.expand(J(t * f) - (t * J(f) - J(J(f)))) == 0)
    for j in range(5):
        Jj = f
        for _ in range(j): Jj = J(Jj)
        lhs = t * f
        for _ in range(j): lhs = J(lhs)
        chk(f"calc(ii) j={j}", sp.expand(lhs - (t * Jj - j * J(Jj))) == 0)
print("calc(ii): J(tf)=tJf-J^2f and J^j(tf)=tJ^jf-jJ^{j+1}f, j<=4")

# lem:calc (iii), (iv), (v)
for n in range(7):
    chk(f"calc(iii)a n={n}", sp.expand(Js(om(n)) - om(n + 1)) == 0)
    chk(f"calc(iii)b n={n}", sp.expand((1 - t) * om(n) - (n + 1) * om(n + 1)) == 0)
    for k in range(7):
        chk(f"calc(iv)b", L(n, t**k) == sp.factorial(k) / sp.factorial(n + k + 1))
for trial in range(3):
    f = rpoly(3)
    for n in range(4):
        for j in range(4):
            Jj = f
            for _ in range(j): Jj = J(Jj)
            chk("calc(iv)a", L(n, Jj) - L(n + j, f) == 0)
            tf = t * f
            for _ in range(j): tf = J(tf)
            chk("calc(v)", L(n, tf) - (L(n, Jj) - (n + j + 1) * L(n, J(Jj))) == 0)
print("calc(iii) n<=6; calc(iv) n<=6,k<=6 and n,j<=3; calc(v) n,j<=3")

# D1: adjoint letters on moment sequences, m_k(w) = int w t^k
for trial in range(4):
    o = rpoly(4)
    m = lambda k, o=o: I01(o * t**k)
    mA = lambda k: I01(Js(o) * t**k)
    mC = lambda k: I01(t * o * t**k)
    for k in range(6):
        chk("adjA", mA(k) == m(k + 1) / (k + 1))
        chk("adjC", mC(k) == m(k + 1))
print("D1: (A^*m)_k = m_{k+1}/(k+1), (C^*m)_k = m_{k+1}")

# eq:deltazero / defect_hasLeft: r_{x_delta} = J^* w_n - w_n/(n+1) + t w_n/(n+1) = 0 as a polynomial
for n in range(7):
    chk("x_delta", sp.expand(Js(om(n)) - om(n) / (n + 1) + t * om(n) / (n + 1)) == 0)
print("x_delta in ker rho (n<=6)")

# polyMom nu q k := int (1-t)^nu/nu! t^k q   (blueprint D2, node 14)
def polyMom(nu, q, k): return L(nu, t**k * q)
for trial in range(3):
    q = rpoly(3)
    for nu in range(4):
        for k in range(5):
            chk("polyMom_X_mul", polyMom(nu, t * q, k) == polyMom(nu, q, k + 1))
            chk("polyMom_one_sub", polyMom(nu, (1 - t) * q, k) == (nu + 1) * polyMom(nu + 1, q, k))
            for j in range(4):
                c = sp.factorial(nu) / sp.factorial(nu + j)
                chk("catMom_eq_polyMom", sp.factorial(k) / sp.factorial(nu + j + k + 1) == polyMom(nu, c * (1 - t)**j, k))
        h = rpoly(3)
        # pair (polyMom nu q) h = sum_k h_k polyMom nu q k  should equal  L_nu(q h)
        hp = sp.Poly(h, t)
        lhs = sum(hp.coeff_monomial(t**k) * polyMom(nu, q, k) for k in range(4))
        chk("pair_polyMom", lhs == L(nu, q * h))
print("polyMom_X_mul, polyMom_one_sub, catMom_eq_polyMom, pair_polyMom")

# lem:Rk: R_k = span{w^* w_n : |w|<=k} = (1-t)^n P_k, dim k+1 (actual polynomials)
for n in range(4):
    for k in range(5):
        polys = [adj(w, om(n)) for w in words(k)]
        M = sp.Matrix([[sp.Poly(p, t).coeff_monomial(t**i) for i in range(n + k + 1)] for p in polys])
        chk(f"Rk rank n={n} k={k}", M.rank() == k + 1)
        for p in polys:
            qq, rr = sp.div(sp.Poly(p, t), sp.Poly((1 - t)**n, t))
            chk("Rk divisible", rr.is_zero and qq.degree() <= k)
print("lem:Rk: rank k+1 and R_k in (1-t)^n P_k, n<=3, k<=4")

# Jp_X_mul on monomials (node 9) and Lmom_Jp_X (node 12) done above via calc(ii), calc(v).
print("FAILURES:", fails)
