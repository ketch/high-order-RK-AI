"""Tests of bseries.py in exact rational arithmetic (and sympy for the polynomial identities).
Run: python3 test_bseries.py   (laptop, a few seconds to a minute).  Every check raises on failure."""
import random, sys, time
from fractions import Fraction as Fr
import sympy as sp
import bseries as B

random.seed(20261211)
T0 = time.time()
def log(*a): print(*a, flush=True)

def rnd(): return Fr(random.randint(-9, 9), random.randint(1, 7))

def rand_method(s):
    A = {(i, j): rnd() for i in range(1, s+1) for j in range(1, i)}
    b = [rnd() for _ in range(s)]
    return A, b

# ---- 1. product = concatenation of tableaux ----
def concat(A1, b1, A2, b2):
    s1, s2 = len(b1), len(b2); A = dict(A1)
    for i in range(1, s2+1):
        for j in range(1, s1+1): A[(s1+i, j)] = b1[j-1]
        for j in range(1, i): A[(s1+i, s1+j)] = A2[(i, j)]
    return A, b1+b2
for trial in range(3):
    A1, b1 = rand_method(3); A2, b2 = rand_method(4); p = 7
    a1, a2 = B.rk_character(A1, b1, p), B.rk_character(A2, b2, p)
    A, b = concat(A1, b1, A2, b2); a12 = B.rk_character(A, b, p)
    bad = [t for t in B.all_trees(p) if B.product(a1, a2, t) != a12[t]]
    assert not bad, bad
log('1. product(a1, a2) = character of the tableau "method 1, then method 2" on all %d trees of order <= 7, 3 random pairs [X]' % len(B.all_trees(7)))

# ---- 2. exact flows ----
th, ph = Fr(2, 3), Fr(-5, 7); p = 7
e1, e2, e12 = B.exact_flow(p, th), B.exact_flow(p, ph), B.exact_flow(p, th+ph)
assert all(B.product(e1, e2, t) == e12[t] == B.product(e2, e1, t) for t in B.all_trees(p))
log('2. e_theta e_phi = e_phi e_theta = e_(theta+phi) through order 7 [X]')

# ---- 3. classical order-6 control: Butcher's 7-stage method of order 6 ----
c = [0, Fr(1, 3), Fr(2, 3), Fr(1, 3), Fr(1, 2), Fr(1, 2), 1]
A = {(2, 1): Fr(1, 3), (3, 2): Fr(2, 3), (4, 1): Fr(1, 12), (4, 2): Fr(1, 3), (4, 3): Fr(-1, 12),
     (5, 1): Fr(-1, 16), (5, 2): Fr(9, 8), (5, 3): Fr(-3, 16), (5, 4): Fr(-3, 8),
     (6, 2): Fr(9, 8), (6, 3): Fr(-3, 8), (6, 4): Fr(-3, 4), (6, 5): Fr(1, 2),
     (7, 1): Fr(9, 44), (7, 2): Fr(-9, 11), (7, 3): Fr(63, 44), (7, 4): Fr(18, 11), (7, 6): Fr(-16, 11)}
b = [Fr(11, 120), 0, Fr(27, 40), Fr(27, 40), Fr(-4, 15), Fr(-4, 15), Fr(11, 120)]
alpha = B.rk_character(A, b, 7); e = B.exact_flow(7)
assert all(alpha[t] == e[t] for t in B.all_trees(6)), 'Butcher order-6 method misremembered'
n7 = sum(alpha[t] != e[t] for t in B.trees_of_order(7))
ident = {t: (1 if t is None else 0) for t in B.all_trees(7)}
E = B.eff_residual(alpha, ident, 7)
assert all(E[t] == 0 for t in B.all_trees(6)) and any(E[t] != 0 for t in B.trees_of_order(7))
log('3. positive control: Butcher 7-stage order-6 method: classical order exactly 6 (%d of 48 order-7 conditions fail); '
    'with d = identity, E = 0 on all 37 trees of order <= 6, not at order 7 [X]' % n7)

# ---- 4. exact solver for d, order by order (d(.) = 0) ----
def solve_d(alpha, p):
    """returns (d through order p-1, first order n <= p at which the conditions are inconsistent or None).
    At order n the conditions are affine in d on order n-1 (d on order n cancels)."""
    d = {B.LEAF: Fr(0)}
    for n in range(2, p+1):
        unk = {t: sp.Symbol('d%d' % k) for k, t in enumerate(B.trees_of_order(n-1))} if n >= 3 else {}
        dd = {t: sp.Rational(x.numerator, x.denominator) for t, x in d.items()}
        dd.update(unk)
        for t in B.trees_of_order(n): dd[t] = sp.Symbol('top')       # must cancel
        if n == 2: dd[(B.LEAF,)] = sp.Symbol('top')
        al = {t: sp.Rational(x.numerator, x.denominator) for t, x in alpha.items()}
        eqs = [sp.expand(B.product(dd, al, t) - B.product({k: sp.Rational(v.numerator, v.denominator) for k, v in B.exact_flow(n).items()}, dd, t))
               for t in B.trees_of_order(n)]
        assert all(not q.has(sp.Symbol('top')) for q in eqs)
        if n == 2:
            if any(q != 0 for q in eqs): return d, n
            continue
        sol = sp.linsolve(eqs, list(unk.values()))
        if sol == sp.EmptySet: return d, n
        (vals,) = list(sol)
        assert all(v.free_symbols == set() for v in vals), 'd not unique'
        for t, v in zip(unk, vals): d[t] = Fr(int(sp.numer(v)), int(sp.denom(v)))
    return d, None

A5 = {(2, 1): Fr(1, 5), (3, 2): Fr(2, 5), (4, 1): Fr(3, 16), (4, 3): Fr(5, 16), (5, 1): Fr(1, 4), (5, 3): Fr(-5, 4), (5, 4): Fr(2)}
b5 = [Fr(1, 6), 0, 0, Fr(2, 3), Fr(1, 6)]
al5 = B.rk_character(A5, b5, 6)
d5, fail = solve_d(al5, 6)
assert fail == 6, fail
log('4. positive control: Butcher (1969) 5-stage method: a unique d with d(.) = 0 solves all conditions through order 5; '
    'order 6 inconsistent [X].  d on orders 3, 4:', {B.show(t): str(v) for t, v in d5.items() if B.order(t) in (3, 4)})
# convention check: the project's beta (alpha then beta = beta then e) is d^(-1); with d(.) = 0 and d = 0 on order 2,
# the order-4 values of d^(-1) are -d.  The project's NOTES list beta on order 4 as 1/960, 1/480, -1/960, -1/480.
log('   (compare: project NOTES give beta = +-1/960, +-1/480 on order 4; here d = %s)' % sorted(str(d5[t]) for t in B.trees_of_order(4)))
A5p = dict(A5); A5p[(4, 3)] += Fr(1, 1000); A5p[(4, 1)] -= Fr(1, 1000)      # same node c_4
d5p, failp = solve_d(B.rk_character(A5p, b5, 6), 6)
assert failp is not None and failp <= 5
log('   negative control: a_43 + 1/1000, a_41 - 1/1000: inconsistent at order %d [X]' % failp)

# ---- 5. D(1) tableau => alpha in H ----
def delta(chi, v, one=1): return chi[B.bracket(v)] + chi[B.graft_leaf(v)] - chi[B.LEAF]*chi[v]
for s in (5, 6, 7):
    A = {(i, j): rnd() for i in range(2, s+1) for j in range(1, i)}
    A[(s, 1)] = 1 - sum(A[(s, j)] for j in range(2, s))                          # c_s = 1
    cs = [sum((A[(i, j)] for j in range(1, i)), Fr(0)) for i in range(1, s+1)]
    bb = [Fr(0)]*s; bb[s-1] = Fr(1)
    for j in range(s-1, 0, -1):                                                  # b_j (1 - c_j) = sum_i b_i a_ij
        bb[j-1] = sum(bb[i-1]*A[(i, j)] for i in range(j+1, s+1)) / (1 - cs[j-1])
    tot = sum(bb); bb = [x/tot for x in bb]
    al = B.rk_character(A, bb, 8)
    assert all(delta(al, v) == 0 for v in B.all_trees(7))
log('5. random D(1) tableaux (c_s = 1, sum b = 1), s = 5, 6, 7: delta_alpha(v) = 0 for all |v| <= 7 [X]')

# ---- 6. the H identity: alpha, d in H, alpha(.) = 1, d(.) = 0  =>  E([v]) + E(v o .) = E(v) ----
def sym_H(name, p, first, cat=False):
    """symbolic character in H through order p with chi(.) = first (cat: on caterpillars only)"""
    chi = {B.LEAF: first}; k = 0
    for n in range(2, p+1):
        for t in sorted(B.trees_of_order(n), key=lambda t: len(t) == 1):   # root degree >= 2 first
            if cat and not B.is_caterpillar(t): continue
            if len(t) == 1:
                v = t[0]; chi[t] = first*chi[v] - chi[B.graft_leaf(v)] if v != B.LEAF else first**2/2
            else:
                chi[t] = sp.Symbol('%s%d' % (name, k)); k += 1
    return chi
def h_identity(p, cat=False, mode='symbolic'):
    al = sym_H('a', p, sp.Integer(1), cat); d = sym_H('d', p, sp.Integer(0), cat)
    e = {t: sp.Rational(1, B.gamma(t)) for t in B.all_trees(p)}
    trees = [t for t in B.all_trees(p) if not cat or B.is_caterpillar(t)]
    if mode == 'random':
        syms = set().union(*[sp.sympify(x).free_symbols for x in list(al.values()) + list(d.values())])
        sub = {x: sp.Rational(random.randint(-10**6, 10**6), random.randint(1, 10**6)) for x in syms}
        al = {t: sp.sympify(x).subs(sub) for t, x in al.items()}; d = {t: sp.sympify(x).subs(sub) for t, x in d.items()}
    E = {t: sp.expand(B.product(d, al, t) - B.product(e, d, t)) for t in trees}
    for v in trees:
        if B.order(v) <= p-1:
            assert sp.expand(E[B.bracket(v)] + E[B.graft_leaf(v)] - E[v]) == 0, (B.show(v))
    return len([v for v in trees if B.order(v) <= p-1])
n = h_identity(6)
log('6. H identity E([v]) + E(v o .) = E(v), all trees: polynomial identity for all %d trees v with |v| <= 5 [X]' % n)
n = h_identity(7, cat=True)
log('   caterpillars: polynomial identity for all %d caterpillars v with |v| <= 6 [X]' % n)
# negative control of the identity: d generic (not in H) -> the identity fails for some v
al = sym_H('a', 5, sp.Integer(1)); dg = {B.LEAF: sp.Integer(0)}
dg.update({t: sp.Symbol('g%d' % k) for k, t in enumerate(B.all_trees(5)) if t != B.LEAF})
e5 = {t: sp.Rational(1, B.gamma(t)) for t in B.all_trees(5)}
Eg = {t: sp.expand(B.product(dg, al, t) - B.product(e5, dg, t)) for t in B.all_trees(5)}
nf = sum(sp.expand(Eg[B.bracket(v)] + Eg[B.graft_leaf(v)] - Eg[v]) != 0 for v in B.all_trees(4))
assert nf > 0
log('   negative control: with d generic (not in H) the identity fails for %d of the 8 trees v with |v| <= 4 [X]' % nf)
# d on the order-n trees cancels from E at order n (generic symbolic alpha and d, all trees of order <= 7)
ag = {B.LEAF: sp.Symbol('A0')}; ag.update({t: sp.Symbol('A%d' % k) for k, t in enumerate(B.all_trees(7)) if t != B.LEAF})
dg = {t: sp.Symbol('D%d' % k) for k, t in enumerate(B.all_trees(7))}
e7 = {t: sp.Rational(1, B.gamma(t)) for t in B.all_trees(7)}
for t in B.all_trees(7):
    Et = sp.expand(B.product(dg, ag, t) - B.product(e7, dg, t))
    assert not any(Et.has(dg[u]) for u in B.trees_of_order(B.order(t))), B.show(t)
log('7. E(t) does not involve d on trees of order |t| (generic alpha, d; all 85 trees of order <= 7) [X]')
if '--catsym' in sys.argv:
    n = h_identity(9, cat=True)
    log('   caterpillars: polynomial identity for all %d caterpillars v with |v| <= 8 [X]' % n)
if '--cat9' in sys.argv:
    for rep in range(3):
        n = h_identity(9, cat=True, mode='random')
    log('   caterpillars |v| <= 8: identity at 3 random rational points (%d trees v each) [X at those points]' % n)
log('all tests passed (%.1f s)' % (time.time()-T0))
