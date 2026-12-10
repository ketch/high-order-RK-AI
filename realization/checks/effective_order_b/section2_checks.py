"""Checker b: exact and numerical checks of NOTES Section 2.
(a) Lemma 1 for random rational characters (not in H), orders <= 7, exact.
(b) Corollary 2: products and inverses of random rational characters in H stay in H (order <= 7), exact.
(c) L_n maps the tangent space h_{n-1} into V_n = {x : x([v]) + x(v o leaf) = 0, |v| = n-1}, n = 3..10,
    full and caterpillar, exact integer arithmetic.  Also dim h_n.
(d) random conjugates beta*e*beta^{-1} (beta(.) = 0): which defect relations through order 6 hold.
(e) abelianization numbers of NOTES 3.1 item 1.
"""
import random
from fractions import Fraction as Fr
import eob

random.seed(12345)
NM = 7


def fv(chi, P):
    v = Fr(1)
    for u in P:
        v *= chi[u]
    return v


def comp(chi, psi, t):
    return chi[t] + sum(fv(chi, P) * psi[R] for (P, R) in eob.cuts(t))


def compose(chi, psi, nmax):
    return {t: comp(chi, psi, t) for t in eob.all_trees(nmax)}


def inverse(chi, nmax):
    psi = {}
    for t in eob.all_trees(nmax):
        s = chi[t]
        for (P, R) in eob.cuts(t):
            if P:  # nonempty forest
                s += fv(chi, P) * psi[R]
        psi[t] = -s
    return psi


def bracket(v):
    return (v,)


def graft(v):
    return eob.canon(v + ((),))


def delta(chi, v):
    return chi[bracket(v)] + chi[graft(v)] - chi[()] * chi[v]


def rnd():
    return Fr(random.randint(-30, 30), random.randint(1, 12))


def random_char(nmax):
    return {t: rnd() for t in eob.all_trees(nmax)}


def random_char_in_H(nmax):
    chi = {(): rnd()}
    for n in range(2, nmax + 1):
        for t in eob.trees_of_order(n):
            if not (len(t) == 1):  # not of the form [v]: free
                chi[t] = rnd()
        for t in eob.trees_of_order(n):
            if len(t) == 1:  # t = [v]: fixed by delta(v) = 0
                v = t[0]
                if v == ():
                    chi[t] = chi[()] ** 2 / 2
                else:
                    chi[t] = chi[()] * chi[v] - chi[graft(v)]
    return chi


# (a) Lemma 1
bad = 0
for trial in range(3):
    chi = random_char(NM)
    psi = random_char(NM)
    cp = compose(chi, psi, NM)
    for v in eob.all_trees(NM - 1):
        lhs = delta(cp, v)
        rhs = delta(chi, v) + sum(fv(chi, P) * delta(psi, R) for (P, R) in eob.cuts(v))
        if lhs != rhs:
            bad += 1
print("(a) Lemma 1, 3 random pairs of rational characters, all v with |v| <= %d: failures = %d" % (NM - 1, bad))

# (b) Corollary 2
bad = 0
for trial in range(3):
    chi = random_char_in_H(NM)
    psi = random_char_in_H(NM)
    assert all(delta(chi, v) == 0 for v in eob.all_trees(NM - 1))
    cp = compose(chi, psi, NM)
    ci = inverse(chi, NM)
    one = compose(chi, ci, NM)
    assert all(one[t] == 0 for t in one)
    for v in eob.all_trees(NM - 1):
        if delta(cp, v) != 0 or delta(ci, v) != 0:
            bad += 1
print("(b) Corollary 2: products and inverses of random characters in H_%d: failures = %d" % (NM - 1, bad))

# (c) L_n maps h_{n-1} into V_n
for cat in (False, True):
    out = []
    for n in range(3, 11):
        rows, cols, M = eob.L_matrix(n, cat)
        ri = {t: k for k, t in enumerate(rows)}
        ci = {u: k for k, u in enumerate(cols)}
        # basis of h_{n-1}: values on order n-1 trees with x([w]) + x(w o leaf) = 0 for |w| = n-2
        # (for n-1 = 2 the relation is 2 x([.]) = 0).  Free coordinates: trees not of the form [w].
        free = [u for u in cols if len(u) != 1]
        basis = []
        for f in free:
            x = {u: 0 for u in cols}
            x[f] = 1
            for u in cols:
                if len(u) == 1:
                    w = u[0]
                    g = graft(w)
                    x[u] = -x[g] if g != u else 0
            basis.append(x)
        # check basis vectors satisfy the relations
        for x in basis:
            for u in cols:
                if len(u) == 1:
                    w = u[0]
                    g = graft(w)
                    assert (x[u] + x[g] == 0) if g != u else x[u] == 0
        viol = 0
        for x in basis:
            y = [sum(M[r][ci[u]] * x[u] for u in cols) for r in range(len(rows))]
            for v in eob.trees_of_order(n - 1):
                if cat and not eob.is_caterpillar(v):
                    continue
                if y[ri[bracket(v)]] + y[ri[graft(v)]] != 0:
                    viol += 1
        out.append("n=%d dim h_{n-1}=%d violations=%d" % (n, len(basis), viol))
    print("(c)", "caterpillar" if cat else "full", "; ".join(out))
print("    dim h_n = T_n - T_{n-1}:", [len(eob.trees_of_order(n)) - (len(eob.trees_of_order(n - 1)) if n > 1 else 0) for n in range(1, 10)])

# (d) random conjugates alpha = beta*e*beta^{-1}
e = {t: Fr(1, eob.gamma(t)) for t in eob.all_trees(7)}
for trial in range(3):
    beta = random_char(7)
    beta[()] = Fr(0)
    alpha = compose(compose(beta, e, 7), inverse(beta, 7), 7)
    # check alpha*beta = beta*e
    ab = compose(alpha, beta, 7)
    be = compose(beta, e, 7)
    assert all(ab[t] == be[t] for t in ab)
    held = [v for v in eob.all_trees(5) if delta(alpha, v) == 0]
    print("(d) random conjugate %d: defect relations through order 6 holding: %d of %d: %s"
          % (trial, len(held), len(eob.all_trees(5)), held))

# (e) abelianization: 1/(1 - V(x)) = sum_{n>=0} T_{n+1} x^n  ->  V
N = 8
S = [len(eob.trees_of_order(n + 1)) for n in range(N + 1)]
inv = [Fr(0)] * (N + 1)
inv[0] = Fr(1)
for k in range(1, N + 1):
    inv[k] = -sum(S[j] * inv[k - j] for j in range(1, k + 1))
V = [-x for x in inv]
V[0] = 0
print("(e) generators of the free Lie algebra by degree 1..%d:" % N, [int(x) for x in V[1:]])
