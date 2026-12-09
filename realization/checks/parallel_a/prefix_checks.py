"""Checks for PREFIX_LEMMA.md (own code).
1. Lemma 1 on the tableau files: for every m and a = p-1-m, beta = b A^a vanishes outside I_m = {stages at level <= m}
   (largest |entry| outside printed), and beta w 1 = <omega_a Q_w> for all words w in A, C with |w| <= m
   (largest defect printed). Also s_m >= L(m+1) for these methods (consistency with Corollary 3).
2. Symbolic identities used in Theorem 2, item 4 (sympy).
3. Profile counts: compositions used in NOTES.md and the profiles excluded by Corollary 3.
4. The monotonicity claim: (L(q)-1)/(q-1) for q = 4..12.
Usage: python3 prefix_checks.py FILE [FILE ...]"""
import sys, itertools
from fractions import Fraction
from mpmath import mp, mpf
import sympy as sp
from own_check import read, levels
mp.dps = 100

def L(q): return 3 * q // 2 - 2 if q % 2 == 0 else 3 * (q - 1) // 2

def word_value(w, a):
    """<omega_a Q_w>, Q_w = w(J,t)1 read right to left, omega_a = (1-t)^a/a!; Q_w = coef t^d;
    <(1-t)^a/a! t^d> = d!/(d+a+1)!"""
    coef, d = Fraction(1), 0
    for x in reversed(w):
        if x == 'A': coef /= (d + 1)
        d += 1
    return coef * Fraction(sp.factorial(d), sp.factorial(d + a + 1))

print("1. Lemma 1 on the tableau files")
for f in sys.argv[1:]:
    s, p, Astr, bstr = read(f)
    A = [[mpf(0)] * s for _ in range(s)]
    dep = {i: set() for i in range(1, s + 1)}
    for (i, j), v in Astr.items():
        A[i - 1][j - 1] = mpf(v)
        if Fraction(v) != 0: dep[i].add(j)
    b = [mpf(bstr[i]) for i in range(1, s + 1)]
    lev = levels(s, dep)
    worst_out, worst_def, ok_count = mpf(0), mpf(0), True
    for m in range(0, p):
        a = p - 1 - m
        beta = b[:]
        for _ in range(a):
            beta = [sum(beta[i] * A[i][j] for i in range(s)) for j in range(s)]
        I = [j for j in range(s) if lev[j] <= m]
        worst_out = max([worst_out] + [abs(beta[j]) for j in range(s) if lev[j] > m])
        if m + 1 >= 4 and len(I) < L(m + 1): ok_count = False
        c = [sum(r) for r in A]
        for n in range(0, m + 1):
            for w in itertools.product('AC', repeat=n):
                v = [mpf(1) if j in I else mpf(0) for j in range(s)]
                for x in reversed(w):
                    if x == 'A': v = [sum(A[i][j] * v[j] for j in I) if i in I else mpf(0) for i in range(s)]
                    else: v = [c[i] * v[i] for i in range(s)]
                val = sum(beta[j] * v[j] for j in I)
                ex = word_value(w, a)
                worst_def = max(worst_def, abs(val - mpf(ex.numerator) / ex.denominator))
    print(f"   {f.split('/')[-1]}: max |b A^a| outside I_m: {mp.nstr(worst_out, 3)}; "
          f"max defect of weighted conditions: {mp.nstr(worst_def, 3)}; s_m >= L(m+1) for all m >= 3: {ok_count}; "
          f"s_m = {[sum(1 for x in lev if x <= m) for m in range(p)]}")

print("2. identities (a symbolic, a >= 0)")
t, a = sp.symbols('t a', nonnegative=True)
x = sp.symbols('x')
for aa in range(0, 5):
    o = lambda k: (1 - t) ** (aa + k) / sp.factorial(aa + k)
    Js = lambda f: sp.integrate(f.subs(t, x), (x, t, 1))
    r1 = sp.simplify(Js(o(0)) - o(1))                                   # beta A has row polynomial omega_{a+1}
    r2 = sp.simplify(o(0) - t * o(0) - (aa + 1) * o(1))                 # mu' = (I-C) - (a+1) A
    z = (1 - t) * o(0)
    r3 = sp.simplify(z * (1 - t) - (aa + 2) * Js(z))                    # z(I-C) - (a+2) zA
    print(f"   a={aa}: J*omega_a - omega_(a+1) = {r1}; omega_a - t omega_a - (a+1) omega_(a+1) = {r2}; "
          f"(1-t) z - (a+2) J* z = {r3}")
r = sp.simplify((1 - t ** 2) / 2 - (1 - t) / 2 - t * (1 - t) / 2)   # bCA: J*(t); bA: 1-t; bAC: t(1-t)
print(f"   row polynomial of b(CA - A/2 - AC/2) (a = 0): {r}")

print("3. profiles (n_1..n_{p-1}), n_k >= 1, sum = s-1")
def comps(total, parts, cap=None):
    for cut in itertools.combinations(range(1, total), parts - 1):
        pr = [y - x for x, y in zip((0,) + cut, cut + (total,))]
        if cap is None or max(pr) <= cap: yield tuple(pr)
def excluded(pr):
    s_m = list(itertools.accumulate((1,) + pr))
    return any(s_m[m] < L(m + 1) for m in range(3, len(s_m)))
for (p, s, cap) in [(7, 9, None), (7, 10, 2), (8, 11, 2), (8, 11, None), (8, 13, 2), (8, 14, 2)]:
    P = list(comps(s - 1, p - 1, cap)); E = [x for x in P if excluded(x)]
    print(f"   p={p}, s={s}, width cap {cap}: {len(P)} profiles, excluded by Corollary 3: {len(E)} {E if len(E) <= 12 else ''}")

print("4. (L(q)-1)/(q-1):", ', '.join(f"q={q}: {Fraction(L(q) - 1, q - 1)} = {float(Fraction(L(q) - 1, q - 1)):.4f}" for q in range(4, 13)))
