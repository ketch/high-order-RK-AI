"""Checker A (parallel_prefix_a), own code for PREFIX_LEMMA.md.
Part 1 (symbolic, sympy): the identities of Theorem 2, items 2, 4, 5, for a = 0..10.
Part 2 (exact, Fraction): (L(q)-1)/(q-1) < 3/2 for q = 4..400, and the profiles of Corollary 3 at
         (p, s) = (7, 9) and (8, 11), all n_k >= 1, plus the width-2 profile counts.
Part 3 (mpmath, 90 digits): Lemma 1 on every tableau file given whose depth equals its order p: for each m, a = p-1-m,
         (i) b A^a vanishes outside I_m (levels = longest-chain levels, exact nonzero test on the decimal strings),
         (ii) the restriction (A', C', 1', beta') satisfies beta' w(A',C') 1' = <omega_a Q_w> for all words |w| <= m
              (classical files: the caterpillar conditions are a subset, so they must hold),
         (iii) s_m >= L(m+1) for m >= 3 (Corollary 3).
Usage: python3 prefix_own.py FILE ..."""
import sys, itertools, re
from fractions import Fraction
from math import factorial
import sympy as sp
from mpmath import mp, mpf, nstr
mp.dps = 90

def L(q): return 3 * q // 2 - 2 if q % 2 == 0 else 3 * (q - 1) // 2

# ---------------- Part 1 ----------------
t, s_ = sp.symbols('t s')
def Jstar(f): return sp.integrate(f.subs(t, s_), (s_, t, 1))
def ang(f): return sp.integrate(f, (t, 0, 1))
print("Part 1: symbolic identities")
ok1 = True
for a in range(0, 11):
    om = lambda k: (1 - t) ** k / sp.factorial(k)
    chk = []
    chk.append(sp.expand(Jstar(om(a)) - om(a + 1)) == 0)                      # beta A has row poly omega_{a+1}
    chk.append(sp.expand(om(a) - t * om(a) - (a + 1) * om(a + 1)) == 0)        # relation -> mu'
    # the three polys omega_a, omega_{a+1}, t omega_a span a 2-dim space (one relation only)
    M = sp.Matrix([[sp.Poly(sp.expand(f), t).coeff_monomial(t ** d) for d in range(a + 2)]
                   for f in (om(a), om(a + 1), t * om(a))])
    chk.append(M.rank() == 2)
    z = (1 - t) * om(a)                                                       # row poly of z = beta(I-C)
    chk.append(sp.expand((1 - t) * z - (a + 2) * Jstar(z)) == 0)              # z(I-C) - (a+2) zA in Fhat_2
    chk.append(sp.simplify(ang(z) - sp.Rational(a + 1, factorial(a + 2))) == 0 and ang(z) > 0)
    chk.append(ang(om(a) * t) > 0)                                            # beta C eta > 0
    # divisibility: every word of length <= 3 containing A has row poly divisible by (1-t)^(a+1)
    for n in range(1, 4):
        for w in itertools.product('AC', repeat=n):
            f = om(a)
            for x in w: f = Jstar(f) if x == 'A' else t * f
            q, r = sp.div(sp.Poly(sp.expand(f), t), sp.Poly((1 - t) ** (a + ('A' in w)), t))
            chk.append(r.is_zero)
    # Lemma 4 step: (1-t)^a/a! * S(t) divisible by (1-t)^(a+1) iff S(1) = 0 -- checked on S = 1 + t (not divisible)
    q, r = sp.div(sp.Poly(sp.expand(om(a) * (1 + t)), t), sp.Poly((1 - t) ** (a + 1), t))
    chk.append(not r.is_zero)
    # b(CA - A/2 - AC/2) has row polynomial zero (a = 0 only, as in the text)
    if a == 0:
        f1 = Jstar(t * 1); f2 = Jstar(sp.Integer(1)); f3 = t * Jstar(sp.Integer(1))
        chk.append(sp.expand(f1 - f2 / 2 - f3 / 2) == 0)
    print(f"  a={a}: {all(chk)} ({len(chk)} identities)")
    ok1 &= all(chk)
print("  all identities hold:", ok1)

# ---------------- Part 2 ----------------
print("Part 2: ratios and profiles")
r = [Fraction(L(q) - 1, q - 1) for q in range(4, 401)]
print("  max over q=4..400 of (L(q)-1)/(q-1):", max(r), "< 3/2:", max(r) < Fraction(3, 2))
print("  values q=4..12:", [str(x) for x in r[:9]])
def comps(total, parts, maxw=None):
    for c in itertools.product(range(1, total + 1), repeat=parts):
        if sum(c) == total and (maxw is None or max(c) <= maxw): yield c
for p, s, maxw in ((7, 9, None), (7, 10, 2), (8, 11, None), (8, 11, 2)):
    allp = list(comps(s - 1, p - 1, maxw)); exc = []
    for c in allp:
        sm = [1 + sum(c[:m]) for m in range(p)]                 # s_m, m = 0..p-1
        if any(sm[m] < L(m + 1) for m in range(3, p)): exc.append(c)
    print(f"  p={p}, s={s}, max width {maxw}: {len(allp)} profiles, {len(exc)} excluded: {exc if len(exc) < 40 else '(many)'}")
# the p = 8, s = 11 inequalities of the text
bad = []
for c in comps(10, 7):
    sm = [1 + sum(c[:m]) for m in range(8)]
    lhs = all(sm[m] >= L(m + 1) for m in range(3, 8))
    rhs = c[4] + c[5] + c[6] <= 5 and c[5] + c[6] <= 4 and c[6] <= 2
    if lhs != rhs: bad.append(c)
print("  p=8, s=11: 'Corollary 3' <=> 'n5+n6+n7<=5, n6+n7<=4, n7<=2' on all profiles:", not bad, bad[:5])

# ---------------- Part 3 ----------------
def read(fn):
    A, b = {}, {}
    for line in open(fn):
        line = line.strip()
        if not line or line.startswith('#'): continue
        f = line.split()
        if f[0] == 'a': A[(int(f[1]), int(f[2]))] = f[3]
        elif f[0] == 'b': b[int(f[1])] = f[2]
    s = max([i for i, j in A] + list(b))
    return s, A, b
def nonzero(x): return Fraction(x) != 0
def word_val(w, a):          # <omega_a Q_w>, Q_w = w(J,t)1 applied right to left; <omega_a t^d> = d!/(d+a+1)!
    coef, d = Fraction(1), 0
    for x in reversed(w):
        if x == 'A': coef /= (d + 1)
        d += 1
    return coef * Fraction(factorial(d), factorial(d + a + 1))
print("Part 3: Lemma 1 and Corollary 3 on the stored tableaux")
for fn in sys.argv[1:]:
    name = fn.split('/')[-1]
    p = int(re.search(r'_p(\d+)', name).group(1)); dep_ = int(re.search(r'_d(\d+)', name).group(1))
    s, As, bs = read(fn)
    A = [[mpf(0)] * s for _ in range(s)]
    for (i, j), v in As.items(): A[i - 1][j - 1] = mpf(v)
    b = [mpf(bs.get(i, '0')) for i in range(1, s + 1)]
    lev = [0] * s
    for i in range(s):
        pr = [j for j in range(i) if (i + 1, j + 1) in As and nonzero(As[(i + 1, j + 1)])]
        lev[i] = max([lev[j] + 1 for j in pr], default=0)
    depth = max(lev) + 1
    if depth != p:
        print(f"  {name}: depth {depth} != order {p}; Lemma 1 not applicable (skipped)"); continue
    worst_out, worst_def, cnt_ok, nw = mpf(0), mpf(0), True, 0
    sm_list = []
    for m in range(p):
        a = p - 1 - m
        I = [j for j in range(s) if lev[j] <= m]; sm_list.append(len(I))
        beta = b[:]
        for _ in range(a): beta = [sum(beta[i] * A[i][j] for i in range(s)) for j in range(s)]
        worst_out = max([worst_out] + [abs(beta[j]) for j in range(s) if lev[j] > m])
        Ar = [[A[i][j] for j in I] for i in I]; cr = [sum(row) for row in Ar]; br = [beta[j] for j in I]
        cols = {(): [mpf(1)] * len(I)}
        for n in range(1, m + 1):
            for w in itertools.product('AC', repeat=n):
                v = cols[w[1:]]
                cols[w] = ([sum(Ar[i][k] * v[k] for k in range(i)) for i in range(len(I))] if w[0] == 'A'
                           else [cr[i] * v[i] for i in range(len(I))])
        for w, v in cols.items():
            ex = word_val(w, a); val = sum(x * y for x, y in zip(br, v))
            worst_def = max(worst_def, abs(val - mpf(ex.numerator) / ex.denominator) / (mpf(ex.numerator) / ex.denominator))
            nw += 1
        if m >= 3 and len(I) < L(m + 1): cnt_ok = False
    print(f"  {name}: depth {depth}, s_m={sm_list}, max|bA^a| outside I_m {nstr(worst_out, 3)}, "
          f"max rel. defect of {nw} weighted conditions {nstr(worst_def, 3)}, s_m >= L(m+1): {cnt_ok}")
