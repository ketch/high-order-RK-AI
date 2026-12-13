# Checker B, round 7: exact checks of the infinite-scale centres (README round 7, "Four groups at infinite scale",
# "A second scaling at X = 0", "The indeterminate opening"), with our own II-beta moments (iib7.jl formula).
# Only the centres (limiting points) are checked here, not the arcs or the orders of tau.
import sympy as sp

k, X, lam = sp.symbols("k X lam")
phi = 6 * k**2 - 15 * k + 10
def ab():
    a = [sp.Integer(1)]; b = [sp.Integer(0)]
    for i in range(1, 6):
        a.append(sp.expand(X * a[-1])); b.append(sp.expand(X * b[-1] + k**i - k**3 * phi))
    return a, b
a, b = ab()
L = lambda v: sp.expand(4 * v[5] - (9 + 6 * k) * v[4] + (5 + 15 * k) * v[3] - 10 * k * v[2])
La, Lb = L(a), L(b)
n = [sp.factor(sp.expand(a[j] * Lb - b[j] * La) / (k * (k - 1))) for j in range(6)]  # primitive n_1..n_6

# 1. the four (p, q) groups: diagonal coefficient and the two vanishing moments
for (p, q, P, Xk) in ((3, 5, 6 * k**2 - 7 * k - 6, 5 * k / 3), (4, 5, 22 * k**3 - 23 * k**2 - 11 * k - 13, (11 * k - 1) / 7),
                      (4, 6, 18 * k**2 - 17 * k - 17, (9 * k - 1) / 6), (3, 6, 3 * k - 5, sp.Rational(5, 2))):
    s, beta = p + q + 3, -(p + 1) * (q + 1)
    diag_ok = all(sp.expand((j + 1) * (j + 2 - s) - beta - (j - p) * (j - q)) == 0 for j in range(3, 7))
    others = [j for j in (3, 4, 5, 6) if j not in (p, q)]
    vals = {j: sp.rem(sp.expand(sp.numer(sp.together(n[j - 1].subs(X, Xk)))), P, k) for j in range(1, 7)}
    zero_ok = all(vals[j] == 0 for j in others)
    nonzero = {j: vals[j] != 0 for j in (p, q)}
    # irreducibility of P over Q and squarefreeness
    print(f"[X] (p,q)=({p},{q}), P={P}: irreducible {sp.Poly(P, k).is_irreducible}; diagonal (j+1)(j+2-s)-beta=(j-p)(j-q): {diag_ok}; "
          f"n_j = 0 mod P for j in {others}: {zero_ok}; n_p, n_q nonzero mod P: {nonzero}")

# 2. X = 0, k = 5/3 (p = 4) and k = 3/2 (p = 5): n_j = X^min(2, j-1) a_j, only A_m vanishes, m = 9 - p
for (p, ks) in ((4, sp.Rational(5, 3)), (5, sp.Rational(3, 2))):
    m = 9 - p
    A = []
    for j in range(1, 7):
        e = min(2, j - 1)
        q_, r_ = sp.div(sp.Poly(sp.expand(n[j - 1]), X), sp.Poly(X**e, X))
        assert r_.is_zero
        A.append(sp.simplify(q_.as_expr().subs({X: 0, k: ks})))
    zeros = [j + 1 for j in range(6) if A[j] == 0]
    print(f"[X] X = 0, k = {ks}: n_j divisible by X^min(2, j-1); central A_j = {A}; vanishing indices {zeros} (stated: only m = {m})")

# 3. indeterminate opening at k = 3/2, X = 2: the primitive formula vanishes; the stated central moments
nc = [sp.Rational(13, 8), sp.Rational(3, 4), 0, 0, sp.Rational(9, 4), sp.Rational(81, 8)]
sub = {k: sp.Rational(3, 2), X: 2}
print("[X] k = 3/2, X = 2: L a =", La.subs(sub), ", L b =", Lb.subs(sub), "(both zero means the formula n = (Lb) a - (La) b vanishes)")
F = [sp.expand((k**i - k**3 * phi).subs(sub)) for i in range(1, 6)]
# n_{i+1} - X n_i = lam F_i for one lam, and L n = 0
lams = [sp.nsimplify((nc[i] - 2 * nc[i - 1]) / F[i - 1]) if F[i - 1] != 0 else None for i in range(1, 6)]
Ln = sp.expand(4 * nc[5] - (9 + 6 * k) * nc[4] + (5 + 15 * k) * nc[3] - 10 * k * nc[2]).subs(sub)
print("[X] stated central moments: n_{i+1} - X n_i over F_i =", lams, "(one common lam = opening relation);",
      "F_i =", F, "; L n =", Ln)
