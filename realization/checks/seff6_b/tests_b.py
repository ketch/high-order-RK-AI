# Checker B: exact tests (rational arithmetic) of the tree code, the composition, Lemmas 1-3 of
# seff6/NOTES.md, the reduction to the square system (Proposition 4), and injectivity of the linearized
# conjugation map (used for uniqueness of the processor in order_b.py).
import random
import sys
from fractions import Fraction as Fr
from trees_b import (trees_of_order, trees_upto, is_caterpillar, compose, cuts, rk_character, gamma,
                     graft, add_root_leaf, LEAF, order, canon)
from eff_b import h_extend, System, tree_list

random.seed(20261211)
fails = 0


def check(cond, msg):
    global fails
    print(('ok   ' if cond else 'FAIL ') + msg)
    if not cond:
        fails += 1


def rnd():
    return Fr(random.randint(-9, 9), random.randint(1, 7))


# 1. tree counts
counts = [len(trees_of_order(n)) for n in range(1, 10)]
check(counts == [1, 1, 2, 4, 9, 20, 48, 115, 286], 'tree counts 1..9: %s' % counts)
cc = [len([t for t in trees_of_order(n) if is_caterpillar(t)]) for n in range(1, 10)]
check(cc == [1, 1, 2, 4, 8, 16, 32, 64, 128], 'caterpillar counts 1..9: %s' % cc)
check(gamma(((),)) == 2 and gamma(((), ())) == 3 and gamma((((),),)) == 6, 'gamma of small trees')

# 2. composition = concatenated tableau (Butcher and Sanz-Serna 1996, p. 105): first (A, b), then (A2, b2)
T7 = trees_upto(7)
for trial in range(3):
    s1, s2 = 3, 4
    A1 = [[rnd() if j < i else Fr(0) for j in range(s1)] for i in range(s1)]
    b1 = [rnd() for _ in range(s1)]
    A2 = [[rnd() if j < i else Fr(0) for j in range(s2)] for i in range(s2)]
    b2 = [rnd() for _ in range(s2)]
    S = s1 + s2
    Ac = [[Fr(0)] * S for _ in range(S)]
    for i in range(s1):
        for j in range(s1):
            Ac[i][j] = A1[i][j]
    for i in range(s2):
        for j in range(s1):
            Ac[s1 + i][j] = b1[j]
        for j in range(s2):
            Ac[s1 + i][s1 + j] = A2[i][j]
    x = rk_character(A1, b1, T7, Fr(0), Fr(1))
    y = rk_character(A2, b2, T7, Fr(0), Fr(1))
    z = rk_character(Ac, b1 + b2, T7, Fr(0), Fr(1))
    ok = all(compose(x, y, t) == z[t] for t in T7)
    okswap = all(compose(y, x, t) == z[t] for t in T7)
    check(ok and not okswap, 'composition (x first, then y) = concatenated tableau on all 85 trees <= 7, '
          'and the reversed product does not (trial %d)' % trial)

# Butcher-Sanz-Serna (1996) eqs (9)-(12): (cd) = d first then c
c = {t: rnd() for t in T7}
d = {t: rnd() for t in T7}
tau = LEAF
t2 = (tau,)
bushy = ((), ())
tall = (((),),)
check(compose(d, c, tau) == d[tau] + c[tau], 'BSS eq (9)')
check(compose(d, c, t2) == d[t2] + c[tau] * d[tau] + c[t2], 'BSS eq (10)')
check(compose(d, c, bushy) == d[bushy] + c[tau] * d[tau] ** 2 + 2 * c[t2] * d[tau] + c[bushy], 'BSS eq (11)')
check(compose(d, c, tall) == d[tall] + c[tau] * d[t2] + c[t2] * d[tau] + c[tall], 'BSS eq (12)')

# associativity (group property) on trees <= 7
x = {t: rnd() for t in T7}
y = {t: rnd() for t in T7}
z = {t: rnd() for t in T7}
xy = {t: compose(x, y, t) for t in T7}
yz = {t: compose(y, z, t) for t in T7}
check(all(compose(xy, z, t) == compose(x, yz, t) for t in T7), 'associativity on trees <= 7')


def delta(chi, v):
    return chi[graft(v)] + chi[add_root_leaf(v)] - chi[LEAF] * chi[v]


# 3. Lemma 2: delta_{chi psi}(v) = delta_chi(v) + sum over trunks R of v of chi(P) delta_psi(R)
T8 = trees_upto(8)
chi = {t: rnd() for t in T8}
psi = {t: rnd() for t in T8}
cp = {t: compose(chi, psi, t) for t in T8}
ok = True
for v in trees_upto(7):
    rhs = delta(chi, v)
    for (R, P) in cuts(v):
        term = delta(psi, R)
        for f in P:
            term *= chi[f]
        rhs += term
    ok = ok and (delta(cp, v) == rhs)
check(ok, 'Lemma 2 (product formula for delta) on all trees v <= 7, random characters')


# 4. Lemma 1 on random rational D(1) tableaux
def random_d1(s):
    while True:
        A = [[rnd() if j < i else Fr(0) for j in range(s)] for i in range(s)]
        b = [Fr(0)] + [rnd() for _ in range(s - 1)]
        if b[s - 1] == 0:
            continue
        cvec = [sum(A[i]) for i in range(s)]
        for j in range(1, s - 1):
            A[s - 1][j] = (b[j] * (1 - cvec[j]) - sum(b[i] * A[i][j] for i in range(j + 1, s - 1))) / b[s - 1]
        A[s - 1][0] = 1 - sum(A[s - 1][1:s - 1])
        b[0] = b[s - 1] * A[s - 1][0] + sum(b[i] * A[i][0] for i in range(1, s - 1))
        sb = sum(b)
        if sb == 0:
            continue
        b = [bi / sb for bi in b]
        cvec = [sum(A[i]) for i in range(s)]
        assert all(sum(b[i] * A[i][j] for i in range(s)) == b[j] * (1 - cvec[j]) for j in range(s))
        return A, b


for s in (5, 6, 7):
    A, b = random_d1(s)
    al = rk_character(A, b, T8, Fr(0), Fr(1))
    check(al[LEAF] == 1 and all(delta(al, v) == 0 for v in trees_upto(7)),
          'Lemma 1: random D(1) tableau s=%d is in H (delta = 0 on all v <= 7)' % s)
A, b = [[rnd() if j < i else Fr(0) for j in range(6)] for i in range(6)], [rnd() for _ in range(6)]
al = rk_character(A, b, T8, Fr(0), Fr(1))
check(any(delta(al, v) != 0 for v in trees_upto(3)), 'negative control: random non-D(1) tableau is not in H')

# 5. Lemma 3 identity E([v]) + E(v o .) = E(v), |v| <= p-1, both forms, p = 6 (all trees) and p = 8 (cat)
for (p, cat) in ((6, False), (7, False), (8, True), (9, True)):
    A, b = random_d1(7)
    trees = [t for n in range(1, p + 1) for t in tree_list(n, cat)]
    al = rk_character(A, b, trees, Fr(0), Fr(1))
    from eff_b import free_trees
    fv = {t: rnd() for t in free_trees(p, cat)}
    g = h_extend(fv, p, cat, Fr(0))
    for t in tree_list(p, cat):
        g[t] = rnd()  # arbitrary values on order p (they must cancel)
    e = {t: Fr(1, gamma(t)) for t in trees}
    for form in ('d', 'beta'):
        def E(t):
            if form == 'd':
                return compose(g, al, t) - compose(e, g, t)
            return compose(al, g, t) - compose(g, e, t)
        vs = [v for n in range(1, p) for v in tree_list(n, cat)]
        ok = all(E(graft(v)) + E(add_root_leaf(v)) == E(v) for v in vs)
        check(ok, 'Lemma 3 identity, form %s, p=%d, cat=%s, %d trees v' % (form, p, cat, len(vs)))
        # E(t) does not depend on g on order-p trees
        g2 = dict(g)
        for t in tree_list(p, cat):
            g2[t] = rnd()
        gsave = g
        g = g2
        vals2 = [E(t) for t in tree_list(p, cat)]
        g = gsave
        vals1 = [E(t) for t in tree_list(p, cat)]
        check(vals1 == vals2, 'E on order-%d trees independent of g on order %d (form %s, cat=%s)' % (p, p, form, cat))
    # negative control: g generic (not in H)
    gg = {t: rnd() for t in trees}
    gg[LEAF] = Fr(0)
    nbad = sum(1 for v in [v for n in range(1, p) for v in tree_list(n, cat)]
               if (compose(gg, al, graft(v)) - compose(e, gg, graft(v))) +
               (compose(gg, al, add_root_leaf(v)) - compose(e, gg, add_root_leaf(v))) !=
               (compose(gg, al, v) - compose(e, gg, v)))
    check(nbad > 0, 'negative control: g not in H breaks the identity for %d trees v (p=%d, cat=%s)' % (nbad, p, cat))

# 6. Proposition 4 as a computation: at a random D(1) tableau and random g in H, the full set of E(t),
# |t| <= p, is determined by the E's of the square system: if those are zero, all are. Test: the linear
# dependence E([v]) = E(v) - E(v o .) recursively expresses every root-degree-1 E through system E's. Done by
# the identity above; here check that every root-degree-1 tree t = [v] of order n >= 3 has v o . in eq_trees.
from eff_b import eq_trees
for (p, cat) in ((6, False), (7, True), (8, True)):
    EQ = set(eq_trees(p, cat))
    ok = all(add_root_leaf(t[0]) in EQ for n in range(3, p + 1) for t in tree_list(n, cat) if len(t) == 1)
    check(ok, 'every [v] of order 3..%d (cat=%s) has v o . among the system trees' % (p, cat))
    S = System({6: 6, 7: 7, 8: 9}[p], p, cat, 'd')
    print('     (s,p,cat)=(%d,%d,%s): unknowns %d (a %d, b %d, g %d), equations %d (D1 %d + 1 + E %d)' %
          (S.s, p, cat, S.n_unk, len(S.A), S.s, len(S.FREE), S.n_eq, S.s, len(S.EQ)))


# 7. Linearized conjugation map L_k: g_k (order k) -> order k+1, L(g)(t) = [t = [C]] g(C) - sum_leaves g(t - leaf)
# Injective for 2 <= k  => the processor is unique once g(.) is fixed (see CHECK.md).
def remove_leaf_all(t):
    """Multiset of trees obtained by removing one leaf (as a list, with multiplicity)."""
    out = []
    for i, ch in enumerate(t):
        if ch == LEAF:
            out.append(canon(t[:i] + t[i + 1:]))
        else:
            for c2 in remove_leaf_all(ch):
                out.append(canon(t[:i] + (c2,) + t[i + 1:]))
    return out


import sympy
for (kmax, cat) in ((7, False), (9, True)):
    for k in range(1, kmax):
        rows = tree_list(k + 1, cat)
        cols = tree_list(k, cat)
        ci = {t: i for i, t in enumerate(cols)}
        M = sympy.zeros(len(rows), len(cols))
        for r, t in enumerate(rows):
            if len(t) == 1:
                M[r, ci[t[0]]] += 1
            for u in remove_leaf_all(t):
                M[r, ci[u]] -= 1
        rk = M.rank()
        # cross-check L numerically against the composition: g = identity + eps * g_k, first order in eps
        check((rk == len(cols)) == (k >= 2), 'L_%d (cat=%s): rank %d of %d columns (injective iff k >= 2)'
              % (k, cat, rk, len(cols)))

# cross-check the formula for L against the composition (exact, with g supported on order k only)
for k in (3, 4):
    trees = trees_upto(k + 1)
    gk = {t: (rnd() if order(t) == k else Fr(0)) for t in trees}
    e = {t: Fr(1, gamma(t)) for t in trees}
    ok = True
    for t in trees_of_order(k + 1):
        lhs = compose(gk, e, t) - compose(e, gk, t)  # "d first then e" - "e first then d"; alpha = e here
        L = (gk[t[0]] if len(t) == 1 else 0) - sum(gk[u] for u in remove_leaf_all(t))
        ok = ok and lhs == L
    check(ok, 'linearized map L_%d agrees with d*e - e*d for d supported on order %d' % (k, k))

# 8. Lower bound (connections/NOTES Prop. 2, seff6/NOTES 2.5): on chains the composition is the product of
# power series, (x*y)(chain_n) = sum_k y(chain_k) x(chain_(n-k)) (chain_0 = empty, value 1).
def chain(n):
    t = LEAF
    for _ in range(n - 1):
        t = graft(t)
    return t


T9 = trees_upto(9)
x = {t: rnd() for t in T9}
y = {t: rnd() for t in T9}
ok = True
for n in range(1, 10):
    lhs = compose(x, y, chain(n))
    rhs = x[chain(n)] + y[chain(n)] + sum(y[chain(k)] * x[chain(n - k)] for k in range(1, n))
    ok = ok and lhs == rhs
check(ok, 'composition on chains = product of power series, n <= 9')
# chains are caterpillars; trunks and hanging pieces of caterpillars are caterpillars (all caterpillars <= 9)
ok = all(is_caterpillar(T) and all(is_caterpillar(f) for f in F)
         for t in T9 if is_caterpillar(t) for (T, F) in cuts(t))
check(ok and all(is_caterpillar(chain(n)) for n in range(1, 10)),
      'caterpillars closed under trunks and hanging pieces (all caterpillars <= 9); chains are caterpillars')
# an explicit s-stage method has b A^(n-1) 1 = 0 for n > s (A nilpotent), checked on random tableaux
for s_ in (4, 6):
    A_ = [[rnd() if j < i else Fr(0) for j in range(s_)] for i in range(s_)]
    b_ = [rnd() for _ in range(s_)]
    al_ = rk_character(A_, b_, [chain(n) for n in range(1, s_ + 3)], Fr(0), Fr(1))
    check(all(al_[chain(n)] == 0 for n in range(s_ + 1, s_ + 3)), 'alpha(chain_n) = 0 for n > s = %d' % s_)

print('FAILURES:', fails)
sys.exit(1 if fails else 0)
