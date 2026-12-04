"""Independent checks of lean/notes/p2c_thmB_blueprint.md (thm:B, proof.tex Section 6).

Written by the checker; does not reuse p2c_thmB_checks.py. Methods differ on purpose:
- moments of (1-t)^n q / n! are computed by binomial expansion of (1-t)^n (not from k!/(n+k+1)!);
- H_j = L_n(J^j h) is computed by literal antidifferentiation and integration in sympy;
- eq:Bsupp is checked by nullspaces of the moment maps on P_3 for concrete n, and the Gram
  determinants are compared with the blueprint's closed forms for n = 0..12;
- lem:rightcut at r = 6 and r = 7 is checked by computing E_r and P Wt_5(A_{1:r}) directly.
Run: python3 check_p2c_thmB.py   (a few seconds)
"""
import itertools
import random
from fractions import Fraction as Fr
from math import comb, factorial

import sympy as sp

t = sp.symbols('t')
OK = []


def check(name, cond):
    OK.append((name, bool(cond)))
    print(('PASS ' if cond else 'FAIL ') + name)


def mom_binom(n, k):
    """int_0^1 t^k (1-t)^n / n! dt by binomial expansion."""
    return sum(Fr((-1) ** i * comb(n, i), k + i + 1) for i in range(n + 1)) / factorial(n)


# ---------------------------------------------------------------- 1. eq:Bsupp and Gram dets
def mvec(n, qcoef, ks):
    # m_k(q w_n) for q = sum q_i t^i
    return [sum(qc * mom_binom(n, k + i) for i, qc in enumerate(qcoef)) for k in ks]


def moment_matrix(n, ks):
    return sp.Matrix([[sp.Rational(mom_binom(n, k + i).numerator, mom_binom(n, k + i).denominator)
                       for i in range(4)] for k in ks])


def blue_det_25(n):  # blueprint: det for m_2..m_5
    d = (n + 2) * (n + 3) ** 2 * (n + 4) ** 3 * (n + 5) ** 3 * (n + 6) ** 3 * (n + 7) ** 2 * (n + 8)
    return Fr(414720, d * factorial(n) ** 3 * factorial(n + 9))


def blue_det_14(n):
    d = (n + 2) * (n + 3) ** 2 * (n + 4) ** 3 * (n + 5) ** 3 * (n + 6) ** 2 * (n + 7)
    return Fr(3456, d * factorial(n) ** 3 * factorial(n + 8))


allok = True
for n in range(13):
    M25 = moment_matrix(n, [2, 3, 4, 5])
    M14 = moment_matrix(n, [1, 2, 3, 4])
    d25, d14 = M25.det(), M14.det()
    allok &= d25 != 0 and d14 != 0
    allok &= Fr(int(sp.numer(d25)), int(sp.denom(d25))) == blue_det_25(n)
    allok &= Fr(int(sp.numer(d14)), int(sp.denom(d14))) == blue_det_14(n)
check('Gram dets m2..m5 and m1..m4 nonzero and equal to blueprint closed forms, n=0..12', allok)

allok = True
for n in range(13):
    # case (i): m3=m4=m5=0 -> 1-dim family, m2 != 0, m1 arbitrary
    N = moment_matrix(n, [3, 4, 5]).nullspace()
    allok &= len(N) == 1
    q = N[0]
    m = (moment_matrix(n, [1, 2, 3, 4, 5]) * q)
    allok &= m[1] != 0
    # blueprint: m2 = -12 q3 / ((n+4)...(n+9) n!)
    allok &= sp.simplify(m[1] - sp.Rational(-12, sp.prod(range(n + 4, n + 10)) * factorial(n)) * q[3]) == 0
    # case (ii): m2=m3=m4=0
    N = moment_matrix(n, [2, 3, 4]).nullspace()
    allok &= len(N) == 1
    q = N[0]
    m = (moment_matrix(n, [1, 2, 3, 4, 5]) * q)
    allok &= m[0] != 0 and m[4] != 0
    allok &= sp.simplify(m[0] - sp.Rational(-6, sp.prod(range(n + 4, n + 9)) * factorial(n)) * q[3]) == 0
    allok &= sp.simplify(m[4] - sp.Rational(720, (n + 4) * (n + 5) * (n + 6) ** 2 * (n + 7) ** 2
                                            * (n + 8) ** 2 * (n + 9) * factorial(n)) * q[3]) == 0
check('eq:Bsupp families (nullspaces on P_3) and blueprint formulas for m1, m2, m5, n=0..12', allok)

# ---------------------------------------------------------------- 2. Step 2 without int r Jh
m1, m2, m3, m4, m5 = sp.symbols('m1:6')
a1, a2, a3, a4 = sp.symbols('a1:5')
eqs = lambda ms: [a1 * ms[0] + a2 * ms[1] + a3 * ms[2] + a4 * ms[3],
                  a1 * ms[1] + a2 * ms[2] + a3 * ms[3] + a4 * ms[4]]
# case (i): m3=m4=m5=0
e = eqs([m1, m2, 0, 0, 0])
sol = sp.solve(e, [a1, a2], dict=True)
check('Step 2 case (i): {int rh, int rth} force a1=a2=0 when m2!=0 (no int rJh)',
      sol == [{a1: 0, a2: 0}])
e = eqs([m1, 0, 0, 0, m5])
sol = sp.solve(e, [a1, a4], dict=True)
check('Step 2 case (ii): {int rh, int rth} force a1=a4=0 when m1 m5 != 0 (no int rJh)',
      sol == [{a1: 0, a4: 0}])
# and the paper's third equation does not add anything in either case (consistent):
J3 = a1 * m2 / 2 + a2 * m3 / 3 + a3 * m4 / 4 + a4 * m5 / 5
check('int rJh vanishes identically on span{t^3,t^4} in case (i)',
      sp.simplify(J3.subs({a1: 0, a2: 0, m3: 0, m4: 0, m5: 0})) == 0)
# case (ii): on span{t^2,t^3}, int r J h = a2 m3/3 + a3 m4/4 = 0
check('int rJh vanishes identically on span{t^2,t^3} in case (ii)',
      sp.simplify(J3.subs({a1: 0, a4: 0, m2: 0, m3: 0, m4: 0})) == 0)

# ---------------------------------------------------------------- 3. H_j by literal integration
al, be = sp.symbols('alpha beta')


def Jop(f):
    return sp.integrate(f, (t, 0, t))


allok = True
dets_seen = {}
for n in range(0, 7):
    w = (1 - t) ** n / sp.factorial(n)
    for d in (2, 3):
        h = t ** d * (al + be * t)
        Hs, f = [], h
        for j in range(5):
            Hs.append(sp.expand(sp.integrate(sp.expand(w * f), (t, 0, 1))))
            f = Jop(f)
        # proof.tex formula
        for j in range(5):
            form = sp.factorial(d) / sp.factorial(n + d + j + 1) * (al + (d + 1) * be / (n + d + j + 2))
            allok &= sp.simplify(Hs[j] - form) == 0
        for j, k in itertools.combinations(range(5), 2):
            M = sp.Matrix([[Hs[j].coeff(al), Hs[j].coeff(be)], [Hs[k].coeff(al), Hs[k].coeff(be)]])
            D = M.det()
            allok &= D != 0
            # blueprint closed form of the determinant
            bf = (sp.factorial(d) ** 2 * (d + 1) / (sp.factorial(n + d + j + 1) * sp.factorial(n + d + k + 1))
                  * (sp.Rational(1, n + d + k + 2) - sp.Rational(1, n + d + j + 2)))
            allok &= sp.simplify(D - bf) == 0
            if (j, k) in [(1, 2), (3, 4), (1, 3), (2, 3)]:
                dets_seen.setdefault((d, j, k), []).append(D)
check('H_j = L_n(J^j h) literal integration = proof.tex formula; all 2x2 dets (j<k<=4) nonzero and '
      '= blueprint remark 4 form, n=0..6, d=2,3', allok)
# blueprint: each det is -c/((n+a)!(n+b)!), c in {12,24,144,288}
allok = True
for (d, j, k), Ds in dets_seen.items():
    found = False
    for a_ in range(0, 12):
        for b_ in range(a_, 12):
            cs = [-(Ds[n] * sp.factorial(n + a_) * sp.factorial(n + b_)) for n in range(7)]
            if all(c == cs[0] for c in cs) and cs[0] in (12, 24, 144, 288):
                found = True
    allok &= found
check('blueprint: det = -c/((n+a)!(n+b)!) with c in {12,24,144,288} for (j,k) in {(1,2),(3,4),(1,3),(2,3)}',
      allok)

# B3b catMom_succ_right via binomial moments
allok = all(mom_binom(N, d + 1) * (N + d + 2) == mom_binom(N, d) * (d + 1) for N in range(10) for d in range(7))
check('B3b catMom N (d+1) (N+d+2) = catMom N d (d+1), N<10, d<7 (binomial moments)', allok)

# ---------------------------------------------------------------- 4. bridge eq:pair
def words(k):
    for l in range(k + 1):
        yield from itertools.product('AC', repeat=l)


def exact_image(wd):
    f = t
    for Z in reversed(wd):
        f = Jop(f) if Z == 'A' else sp.expand(t * f)
    return sp.expand(f)


allok = True
for wd in words(3):
    img = exact_image(wd)
    for j in range(5):
        for n in range(4):
            lhs = sp.integrate(sp.expand((1 - t) ** n / sp.factorial(n) * exact_image(('A',) * j + wd)), (t, 0, 1))
            rhs = sp.integrate(sp.expand((1 - t) ** (n + j) / sp.factorial(n + j) * img), (t, 0, 1))
            allok &= sp.simplify(lhs - rhs) == 0
check('bridge: L_n(A^j w . t) = L_{n+j}(w . t), |w|<=3, j<=4, n<=3 (literal integrals)', allok)

# ---------------------------------------------------------------- 5. Step 0 index facts
S = 12
A = sp.Matrix(S, S, lambda i, j: sp.Symbol(f'a{i}_{j}') if j < i else 0)
b = sp.Matrix(S, 1, lambda i, j: sp.Symbol(f'b{i}'))
ATb = A.T * b
check('Step 0: (A^T b) at 0-based index 11 is 0, at index 10 is b11*a11_10 (= b_12 a_{12,11})',
      ATb[11] == 0 and sp.expand(ATb[10] - sp.Symbol('b11') * sp.Symbol('a11_10')) == 0)
# peelB a 12 b j = sum_{i<12, j<i} b_i a_ij : same as ATb[j]
check('peelB a 12 b 10 has exactly one term (filter (10<.) on range 12 = {11})',
      [i for i in range(12) if 10 < i] == [11])


# ---------------------------------------------------------------- 6. lem:rightcut r=6 vs r=7
def right_data(Arat, k):
    s = Arat.shape[0]
    c = Arat * sp.ones(s, 1)
    C = sp.diag(*c)
    ws = list(words(k))
    vecs, polys = [], []
    for wd in ws:
        v = c
        for Z in reversed(wd):
            v = (Arat * v) if Z == 'A' else (C * v)
        vecs.append(v)
        lam_img = exact_image(wd)
        polys.append([lam_img.coeff(t, i) for i in range(1, k + 2)])
    return ws, vecs, polys


def E_dim(Arat, k, r):
    ws, vecs, polys = right_data(Arat, k)
    V = sp.Matrix.hstack(*vecs)[1:r, :]  # stages 2..r
    P = sp.Matrix(polys).T  # (k+1) x |words|
    ker = V.nullspace()
    if not ker:
        return 0, []
    img = P * sp.Matrix.hstack(*ker)
    return img.rank(), ker


def PWt_dim(Arat, q):
    r = Arat.shape[0]
    c = Arat * sp.ones(r, 1)
    C = sp.diag(*c)
    u = sp.Matrix(sp.symbols(f'u0:{r}'))
    eqs_ = []
    for wd in words(q - 2):
        v = c
        for Z in reversed(wd):
            v = (Arat * v) if Z == 'A' else (C * v)
        lamw = exact_image(wd).coeff(t, len(wd) + 1)
        cpow = c
        for _ in range(len(wd)):
            cpow = C * cpow
        eqs_.append((u.T * v)[0] - lamw * (u.T * cpow)[0])
    M = sp.Matrix([[sp.diff(e_, ui) for ui in u] for e_ in eqs_])
    ker = M.nullspace()
    if not ker:
        return 0
    K_ = sp.Matrix.hstack(*ker)
    return K_[1:, :].rank()  # dimension of P Wt_q


def rand_tab(s, seed):
    rng = random.Random(seed)
    return sp.Matrix(s, s, lambda i, j: sp.Rational(rng.randint(-9, 9), rng.randint(1, 5)) if j < i else 0)


allok = True
for seed in (1, 2):
    A12 = rand_tab(12, seed)
    for r in (6, 7):
        dE, _ = E_dim(A12, 3, r)
        dW = PWt_dim(A12[:r, :r], 5)
        allok &= (4 - dE <= dW <= r - 4) and dE >= 4 - (r - 4)
        print(f'   random seed {seed}, r={r}: dim E_r={dE}, dim P Wt_5(A_1:r)={dW}')
check('lem:rightcut at r=6,7 on random 12-stage tableaux: 4-dim E_r <= dim PWt_5 <= r-4', allok)

# a block with large P Wt_5: first 7 stages with all nodes equal on stages 2..7 except structure
# use a tableau whose 7-stage block has c_i = 1/2 for stages 2..7 and A_{ij} sparse (reducible-ish but
# still irreducible check is not required for the inequality on the left side of lem:rightcut).
Ablk = sp.zeros(12, 12)
Abase = rand_tab(12, 7)
Ablk[:, :] = Abase
# a structured 6-stage block in stages 1..6 (c = 0,1/4,1/4,1/2,3/4,1; written from memory as Butcher's RK5, not verified to be it)
B6 = [[0] * 6,
      [sp.Rational(1, 4), 0, 0, 0, 0, 0],
      [sp.Rational(1, 8), sp.Rational(1, 8), 0, 0, 0, 0],
      [0, 0, sp.Rational(1, 2), 0, 0, 0],
      [sp.Rational(3, 16), sp.Rational(-3, 8), sp.Rational(3, 8), sp.Rational(9, 16), 0, 0],
      [sp.Rational(-3, 7), sp.Rational(8, 7), sp.Rational(6, 7), sp.Rational(-12, 7), sp.Rational(8, 7), 0]]
for i in range(6):
    for j in range(12):
        Ablk[i, j] = B6[i][j] if j < 6 else 0
allok = True
for r in (6, 7):
    dE, _ = E_dim(Ablk, 3, r)
    dW = PWt_dim(Ablk[:r, :r], 5)
    print(f'   structured block, r={r}: dim E_r={dE}, dim P Wt_5(A_1:r)={dW}')
    allok &= (4 - dE <= dW <= r - 4)
check('lem:rightcut at r=6,7 with a structured 6-stage block in stages 1..6', allok)

# E_7 elements: v_y vanishes on 0-based indices 0..6 (stage 1 automatically), so support 7..11
A12 = rand_tab(12, 3)
dE7, ker = E_dim(A12, 3, 7)
ws, vecs, polys = right_data(A12, 3)
Vfull = sp.Matrix.hstack(*vecs)
allok = all(all(x == 0 for x in (Vfull * kv)[:7]) for kv in ker)
check('E_7 combinations vanish on 0-based 0..6 (stage 1 included), i.e. supported on stages 8..12', allok)

print()
print(f'{sum(o for _, o in OK)}/{len(OK)} checks passed')
