"""Independent check (checker A) of realization/effective_order/seff6: effective-order conditions in FLINT balls.

Written from scratch; nothing is imported from the author's code.  The certified boxes data/*.json of the author
are read only for their numbers (layout: x = [a_ij in AIDX order] + [b_1..b_s] + [d on DFREE trees];
'free' lists the indices of the box coordinates, 'mid' their midpoints; 'fixed' the exact rational ones).

Conventions (checked against Butcher and Sanz-Serna 1996, eqs. (8), (9)-(14); see CHECK.md):
- Trees are canonical strings: leaf "()", t = "(" + sorted child strings + ")".
- Character a: values on trees, a(empty) = 1.  prod(a, b) = "a first, then b": B(b, B(a, y)) = B(prod(a, b), y).
  Computed here by a recursive trunk expansion (for each child: cut it off, factor a(child), or keep a trunk
  of it), not by enumerating vertex sets.  Checked against concatenation of RK tableaux (exact).
- Effective order >= p with processor d (Butcher and Sanz-Serna (8)/(14): (cd)(t) = (de)(t), "cd" = d first):
      E1(t) = prod(d, alpha)(t) - prod(e, d)(t) = 0,   |t| <= p,
  second form  E2(t) = alpha(t) - prod(dinv, prod(e, d))(t), dinv the group inverse of d.

Usage: python indep.py controls            (exact controls; Fractions)
       python indep.py box FILE.json [--krawczyk] [--neg]
"""
import sys, json, random, time
from fractions import Fraction as Fr
from functools import lru_cache

# ---------------- trees ----------------
LEAF = "()"

def mk(children):
    return "(" + "".join(sorted(children)) + ")"

@lru_cache(maxsize=None)
def kids(t):
    out, depth, start = [], 0, None
    for i, ch in enumerate(t[1:-1]):
        if ch == "(":
            if depth == 0: start = i
            depth += 1
        else:
            depth -= 1
            if depth == 0: out.append(t[1:-1][start:i+1])
    return tuple(out)

def size(t): return t.count("(")

@lru_cache(maxsize=None)
def gamma(t):
    g = size(t)
    for c in kids(t): g *= gamma(c)
    return g

@lru_cache(maxsize=None)
def add_leaf_anywhere(t):
    ks = list(kids(t)); res = {mk(ks + [LEAF])}
    for i, c in enumerate(ks):
        for c2 in add_leaf_anywhere(c):
            res.add(mk(ks[:i] + [c2] + ks[i+1:]))
    return frozenset(res)

@lru_cache(maxsize=None)
def trees(n):
    if n == 1: return (LEAF,)
    s = set()
    for t in trees(n-1): s |= add_leaf_anywhere(t)
    return tuple(sorted(s))

def caterpillar(t):
    return sum(1 for c in kids(t) if c != LEAF) <= 1 and all(caterpillar(c) for c in kids(t))

def rootdeg(t): return len(kids(t))
def bracket(v): return mk([v])
def graft(v): return mk(list(kids(v)) + [LEAF])

def parse_author(s):
    """author's strings: '.' one vertex, '[x,y]' root with children x, y"""
    pos = 0
    def rec():
        nonlocal pos
        if s[pos] == '.':
            pos += 1; return LEAF
        assert s[pos] == '['; pos += 1; ch = [rec()]
        while s[pos] == ',':
            pos += 1; ch.append(rec())
        assert s[pos] == ']'; pos += 1
        return mk(ch)
    t = rec(); assert pos == len(s); return t

# ---------------- characters ----------------
def trunks(t, a, one, memo):
    """dict: trunk tree r (root kept) -> sum over vertex sets S with t|S = r of prod a(hanging pieces)"""
    if t in memo: return memo[t]
    cur = {(): one}
    for c in kids(t):
        new = {}
        tc = trunks(c, a, one, memo)
        for lst, co in cur.items():
            k = lst; v = co * a[c]
            new[k] = new[k] + v if k in new else v
            for r, cr in tc.items():
                k = tuple(sorted(lst + (r,))); v = co * cr
                new[k] = new[k] + v if k in new else v
        cur = new
    out = {}
    for lst, co in cur.items():
        r = mk(list(lst)); out[r] = out[r] + co if r in out else co
    memo[t] = out
    return out

def prod(a, b, T, one):
    """(a first, then b) on the list of trees T (T must be closed under subtrees/trunks)"""
    memo = {}; out = {}
    for t in T:
        s = a[t]
        for r, co in trunks(t, a, one, memo).items():
            s = s + co * b[r]
        out[t] = s
    return out

def inverse(d, T, zero, one):
    """x with prod(d, x) = identity (x(t) = 0 for t nonempty), order by order"""
    x = {}; memo = {}
    for t in sorted(T, key=size):
        s = d[t]
        for r, co in trunks(t, d, one, memo).items():
            if r != t: s = s + co * x[r]
        x[t] = zero - s
    return x

def rk_char(A, b, T, zero, one):
    """A: dict (i, j) -> a_ij (1-based, i > j), b: list"""
    s = len(b); Phi = {}
    def phi(t):
        if t in Phi: return Phi[t]
        v = [one]*s
        for c in kids(t):
            pc = phi(c)
            w = [zero]*s
            for (i, j), x in A.items(): w[i-1] = w[i-1] + x * pc[j-1]
            v = [p_ * q for p_, q in zip(v, w)]
        Phi[t] = v; return v
    out = {}
    for t in T:
        acc = zero
        for bi, f in zip(b, phi(t)): acc = acc + bi * f
        out[t] = acc
    return out

def concat(A1, b1, A2, b2):
    s1 = len(b1); A = dict(A1)
    for (i, j), v in A2.items(): A[(i+s1, j+s1)] = v
    for i in range(1, len(b2)+1):
        for j in range(1, s1+1): A[(i+s1, j)] = b1[j-1]
    return A, list(b1) + list(b2)

def all_trees(p, cat=False):
    return [t for n in range(1, p+1) for t in trees(n) if not cat or caterpillar(t)]

def Fset(n, cat):
    """trees of order 3..n with root degree >= 2"""
    return [t for t in all_trees(n, cat) if size(t) >= 3 and rootdeg(t) >= 2]

def h_extend(dvals, p, zero, cat, rnd_top):
    """d(.) = 0, d([.]) = 0, d([v]) = -d(v o .) for |v| >= 2 (orders <= p-1); root degree >= 2 from dvals;
    order p: rnd_top(t) (cancels)."""
    d = {LEAF: zero}
    for n in range(2, p+1):
        for t in sorted(trees(n), key=lambda t: rootdeg(t) == 1):
            if n == p: d[t] = rnd_top(t); continue
            if rootdeg(t) == 1:
                v = kids(t)[0]; d[t] = zero if v == LEAF else zero - d[graft(v)]
            else:
                d[t] = dvals[t] if t in dvals else rnd_top(t)   # non-caterpillars in the cat case: arbitrary
    return d

def E1(alpha, d, p, T, zero, one, efl):
    da = prod(d, alpha, T, one); ed = prod(efl, d, T, one)
    return {t: da[t] - ed[t] for t in T}

def E2(alpha, d, T, zero, one, efl):
    ed = prod(efl, d, T, one); di = inverse(d, T, zero, one); c = prod(di, ed, T, one)
    return {t: alpha[t] - c[t] for t in T}

# ---------------- exact controls ----------------
def controls():
    log = lambda *a: print(*a, flush=True)
    cnt = [len(trees(n)) for n in range(1, 9)]
    log('tree counts 1..8:', cnt); assert cnt == [1, 1, 2, 4, 9, 20, 48, 115]
    cc = [sum(1 for t in trees(n) if caterpillar(t)) for n in range(1, 10)]
    log('caterpillar counts 1..9:', cc); assert cc == [1] + [2**(n-2) for n in range(2, 10)]
    for n in range(3, 10):
        assert sum(1 for t in trees(n) if caterpillar(t) and rootdeg(t) >= 2) == 2**(n-3)
    # counts of F(n) (root degree >= 2, orders 3..n): T_n - T_(n-1) per order
    for n in range(3, 9):
        assert sum(1 for t in trees(n) if rootdeg(t) >= 2) == len(trees(n)) - len(trees(n-1))
    log('F counts: all trees F(5) = %d, F(6) = %d; caterpillars F(6) = %d, F(7) = %d, F(8) = %d' %
        (len(Fset(5, False)), len(Fset(6, False)), len(Fset(6, True)), len(Fset(7, True)), len(Fset(8, True))))
    T7 = all_trees(7); one, zero = Fr(1), Fr(0)
    efl = {t: Fr(1, gamma(t)) for t in T7}
    random.seed(11)
    rnd = lambda: Fr(random.randint(-9, 9), random.randint(1, 6))
    # 1. product = tableau concatenation
    for trial in range(3):
        s1, s2 = 3, 4
        A1 = {(i, j): rnd() for i in range(2, s1+1) for j in range(1, i)}; b1 = [rnd() for _ in range(s1)]
        A2 = {(i, j): rnd() for i in range(2, s2+1) for j in range(1, i)}; b2 = [rnd() for _ in range(s2)]
        a1 = rk_char(A1, b1, T7, zero, one); a2 = rk_char(A2, b2, T7, zero, one)
        A, b = concat(A1, b1, A2, b2); a12 = rk_char(A, b, T7, zero, one)
        p12 = prod(a1, a2, T7, one); p21 = prod(a2, a1, T7, one)
        assert all(p12[t] == a12[t] for t in T7)
        nbad = sum(1 for t in T7 if p21[t] != a12[t])
        log('1. product = concatenated tableau (method 1 first) on all %d trees |t| <= 7: True; reversed order '
            'differs on %d trees (negative control)' % (len(T7), nbad))
        assert nbad > 0
    # 1b. Butcher-Sanz-Serna (10)-(12) explicitly with c = method, d = processor: (cd) = prod(d, c)
    c = {t: rnd() for t in T7}; d = {t: rnd() for t in T7}
    P = prod(d, c, T7, one)
    tau, t2, bushy3, tall3 = LEAF, mk([LEAF]), mk([LEAF, LEAF]), mk([mk([LEAF])])
    assert P[tau] == d[tau] + c[tau]
    assert P[t2] == d[t2] + c[tau]*d[tau] + c[t2]                                           # (10)
    assert P[bushy3] == d[bushy3] + c[tau]*d[tau]**2 + 2*c[t2]*d[tau] + c[bushy3]           # (11)
    assert P[tall3] == d[tall3] + c[tau]*d[t2] + c[t2]*d[tau] + c[tall3]                    # (12)
    log('1b. prod(d, c) reproduces Butcher-Sanz-Serna (9)-(12) for "cd" (d acts first): True')
    # 2. group inverse: both sides
    di = inverse(d, T7, zero, one)
    l, r = prod(d, di, T7, one), prod(di, d, T7, one)
    assert all(l[t] == 0 and r[t] == 0 for t in T7)
    log('2. group inverse: d dinv = dinv d = identity through order 7: True')
    # 3. classical RK4: d = 0 gives E = 0 through order 4, not at order 5
    A = {(2, 1): Fr(1, 2), (3, 2): Fr(1, 2), (4, 3): Fr(1)}; b = [Fr(1, 6), Fr(1, 3), Fr(1, 3), Fr(1, 6)]
    al = rk_char(A, b, T7, zero, one); dz = {t: zero for t in T7}
    E = E1(al, dz, 7, all_trees(5), zero, one, efl)
    assert all(E[t] == 0 for t in all_trees(4)) and any(E[t] != 0 for t in trees(5))
    log('3. RK4 with d = identity: E = 0 on all 8 trees |t| <= 4, nonzero on %d of 9 order-5 trees' %
        sum(1 for t in trees(5) if E[t] != 0))
    # 4. conjugate of RK4 by a generic d0: alpha' = d0^-1 . RK4 . d0 has E = 0 through order 4 (both forms)
    d0 = {t: rnd() for t in T7}; d0[LEAF] = rnd()
    alp = prod(prod(inverse(d0, T7, zero, one), al, T7, one), d0, T7, one)
    Ea = E1(alp, d0, 7, all_trees(6), zero, one, efl); Eb = E2(alp, d0, all_trees(6), zero, one, efl)
    ok = all(Ea[t] == 0 and Eb[t] == 0 for t in all_trees(4))
    bad5 = sum(1 for t in trees(5) if Ea[t] != 0)
    log('4. alpha = d0^-1 RK4 d0 (d0 generic, d0(.) != 0): E1 = E2 = 0 through order 4: %s; E1 != 0 on %d of 9 '
        'order-5 trees' % (ok, bad5)); assert ok and bad5 > 0
    # 5. Butcher 1969 5-stage method (as quoted in effective_order/LITERATURE.md): order-by-order exact solve
    A69 = {(2, 1): Fr(1, 5), (3, 2): Fr(2, 5), (4, 1): Fr(3, 16), (4, 3): Fr(5, 16), (5, 1): Fr(1, 4),
           (5, 3): Fr(-5, 4), (5, 4): Fr(2)}
    b69 = [Fr(1, 6), 0, 0, Fr(2, 3), Fr(1, 6)]
    for label, AA, pmax in (('Butcher 1969', A69, 6), ('Butcher 1969 with a43 + 1/1000, a41 - 1/1000',
                            {**A69, (4, 3): Fr(5, 16)+Fr(1, 1000), (4, 1): Fr(3, 16)-Fr(1, 1000)}, 6)):
        al = rk_char(AA, b69, all_trees(pmax), zero, one)
        res = solve_order_by_order(al, pmax, efl)
        log('5. %s: effective order (d(.) = 0, order-by-order exact solve) = %d; d on order 4: %s' %
            (label, res[0], res[1]))
    # 6. Lemma 1, Lemma 2 (product formula for delta), Lemma 3 identity, exact random tests
    lemma_tests(T7, efl)

def solve_linear(rows, rhs):
    """exact: returns a solution or None if inconsistent (free variables set to 0)"""
    m = [list(r) + [v] for r, v in zip(rows, rhs)]; n = len(rows[0]) if rows else 0
    piv = []; r = 0
    for col in range(n):
        k = next((i for i in range(r, len(m)) if m[i][col] != 0), None)
        if k is None: continue
        m[r], m[k] = m[k], m[r]
        for i in range(len(m)):
            if i != r and m[i][col] != 0:
                f = m[i][col] / m[r][col]; m[i] = [x - f*y for x, y in zip(m[i], m[r])]
        piv.append(col); r += 1
    if any(all(x == 0 for x in row[:-1]) and row[-1] != 0 for row in m): return None
    x = [Fr(0)]*n
    for i, col in enumerate(piv): x[col] = m[i][-1] / m[i][col]
    return x

def solve_order_by_order(al, pmax, efl):
    one, zero = Fr(1), Fr(0)
    d = {t: zero for t in all_trees(pmax)}
    got = 1; d4 = None
    for n in range(2, pmax+1):
        T = all_trees(n); unk = list(trees(n-1)) if n >= 3 else [mk([LEAF])]
        # d(.) = 0 fixed; at n = 2 the unknown d([.]) cancels (order n); use the n-1 trees as unknowns
        unk = list(trees(n-1)) if n - 1 >= 2 else []
        base = E1(al, d, n, T, zero, one, efl)
        cols = []
        for u in unk:
            d2 = dict(d); d2[u] = one
            Eu = E1(al, d2, n, T, zero, one, efl); cols.append([Eu[t] - base[t] for t in trees(n)])
        rows = [[cols[k][i] for k in range(len(unk))] for i in range(len(trees(n)))]
        rhs = [-base[t] for t in trees(n)]
        if unk:
            sol = solve_linear(rows, rhs)
        else:
            sol = [] if all(v == 0 for v in rhs) else None
        if sol is None: break
        for u, v in zip(unk, sol): d[u] = v
        # check lower orders still hold (nonlinear terms): recompute all E through n
        Echk = E1(al, d, n, T, zero, one, efl)
        assert all(Echk[t] == 0 for t in T)
        got = n
        if n == 5: d4 = sorted(str(d[u]) for u in unk)
    return got, d4

def lemma_tests(T7, efl):
    log = lambda *a: print(*a, flush=True)
    one, zero = Fr(1), Fr(0)
    random.seed(5)
    rnd = lambda: Fr(random.randint(-9, 9), random.randint(1, 6))
    def delta(x, v): return x[bracket(v)] + x[graft(v)] - x[LEAF]*x[v]
    T6 = all_trees(6)
    # Lemma 1: random rational D(1) tableaux (b from D(1) by back substitution, then normalized)
    for s in (5, 6):
        while True:
            A = {(i, j): rnd() for i in range(2, s+1) for j in range(1, i)}
            cvec = [sum((A[(i, j)] for j in range(1, i)), zero) for i in range(1, s+1)]
            # force c_s = 1 by adjusting a_{s,1}
            A[(s, 1)] += 1 - cvec[s-1]; cvec[s-1] = Fr(1)
            if all(cj != 1 for cj in cvec[:-1]): break
        b = [zero]*s; b[s-1] = one
        for j in range(s-1, 0, -1):     # b_j (1 - c_j) = sum_{i>j} b_i a_ij
            b[j-1] = sum((b[i-1]*A[(i, j)] for i in range(j+1, s+1)), zero) / (1 - cvec[j-1])
        tot = sum(b); b = [x/tot for x in b]
        al = rk_char(A, b, T7, zero, one)
        assert all(delta(al, v) == 0 for v in all_trees(6))
    log('6a. Lemma 1: delta_alpha(v) = 0 for all |v| <= 6 on random rational D(1) tableaux (s = 5, 6): True')
    # Lemma 2 (product formula) with random characters: delta_{x.y}(v) = delta_x(v) + sum_R x(P_R) delta_y(R)
    x = {t: rnd() for t in T7}; y = {t: rnd() for t in T7}
    xy = prod(x, y, T7, one)
    for v in T6:
        rhs = delta(x, v)
        for r, co in trunks(v, x, one, {}).items(): rhs += co * delta(y, r)
        assert delta(xy, v) == rhs
    log('6b. product formula for delta (Lemma 2 / effective_order NOTES Lemma 1) on all |v| <= 6, random characters: True')
    # e in H
    assert all(delta(efl, v) == 0 for v in T6)
    # Lemma 3: alpha in H with alpha(.) = 1 (from a D(1) tableau above), d from random free values via h_extend
    for p in (5, 6, 7):
        Tp = all_trees(p)
        dv = {t: rnd() for t in Fset(p-1, False)}
        d = h_extend(dv, p, zero, False, lambda t: rnd())
        Ev = E1(al, d, p, Tp, zero, one, efl)
        ok = all(Ev[bracket(v)] + Ev[graft(v)] == Ev[v] for v in all_trees(p-1))
        # negative control: d not in H (break one relation at order p-1)
        d2 = dict(d); tb = next(t for t in trees(p-1) if rootdeg(t) == 1); d2[tb] += 1
        Ev2 = E1(al, d2, p, Tp, zero, one, efl)
        nbad = sum(1 for v in all_trees(p-1) if Ev2[bracket(v)] + Ev2[graft(v)] != Ev2[v])
        log('6c. Lemma 3 identity E([v]) + E(v o .) = E(v) for all |v| <= %d (alpha D(1) tableau, d in H): %s; '
            'with d([w]) + 1 for one order-%d tree [w] (d not in H): fails for %d trees v' % (p-1, ok, p-1, nbad))
        assert ok and nbad > 0
    # Remark of NOTES 1 (normalization d(.)): if d works for alpha, so does e_theta . d (e_theta first);
    # the NOTES write d . e_theta: test both on an exact example (alpha = d0^-1 . RK4 . d0)
    A = {(2, 1): Fr(1, 2), (3, 2): Fr(1, 2), (4, 3): Fr(1)}; b = [Fr(1, 6), Fr(1, 3), Fr(1, 3), Fr(1, 6)]
    rk4 = rk_char(A, b, T7, zero, one)
    d0 = {t: rnd() for t in T7}; d0[LEAF] = zero
    alp = prod(prod(inverse(d0, T7, zero, one), rk4, T7, one), d0, T7, one)
    th = Fr(2, 7); eth = {t: th**size(t)/gamma(t) for t in T7}
    T4 = all_trees(4)
    dl = prod(eth, d0, T7, one); dr = prod(d0, eth, T7, one)
    El = E1(alp, dl, 4, T4, zero, one, efl); Er = E1(alp, dr, 4, T4, zero, one, efl)
    log('6d. normalization of d(.): e_theta then d works: %s; d then e_theta works: %s (nonzero E on %d of 8 trees)'
        % (all(El[t] == 0 for t in T4), all(Er[t] == 0 for t in T4), sum(1 for t in T4 if Er[t] != 0)))

# ---------------- ball checks on the boxes ----------------
class Dual:
    __slots__ = ('v', 'g')
    def __init__(self, v, g=None): self.v, self.g = v, g
    def _c(o): return o if isinstance(o, Dual) else Dual(o)
    def __add__(self, o):
        o = Dual._c(o)
        if self.g is None: g = o.g
        elif o.g is None: g = self.g
        else: g = [x + y for x, y in zip(self.g, o.g)]
        return Dual(self.v + o.v, g)
    __radd__ = __add__
    def __neg__(self): return Dual(-self.v, None if self.g is None else [-x for x in self.g])
    def __sub__(self, o): return self + (-Dual._c(o))
    def __rsub__(self, o): return Dual._c(o) + (-self)
    def __mul__(self, o):
        o = Dual._c(o)
        if self.g is None and o.g is None: g = None
        elif self.g is None: g = [self.v * y for y in o.g]
        elif o.g is None: g = [o.v * x for x in self.g]
        else: g = [self.v * y + o.v * x for x, y in zip(self.g, o.g)]
        return Dual(self.v * o.v, g)
    __rmul__ = __mul__

def box_check(path, do_kraw, do_neg):
    import flint
    from flint import arb, fmpq, arb_mat
    flint.ctx.prec = 1400
    log = lambda *a: print(*a, flush=True)
    T0 = time.time()
    bx = json.load(open(path))
    p, s, cat = bx['p'], bx['s'], bx['cat']
    AIDX = [tuple(k) for k in bx['AIDX']]
    DFREE = [parse_author(u) for u in bx['DFREE']]
    myF = Fset(p-1, cat)
    assert sorted(DFREE) == sorted(myF) and len(set(DFREE)) == len(DFREE), 'DFREE differs from my F(p-1)'
    N = len(AIDX) + s + len(DFREE)
    fixed = {int(j): fmpq(*map(int, v.split('/'))) if '/' in v else fmpq(int(v)) for j, (ij, v) in bx['fixed'].items()}
    for j, (ij, v) in bx['fixed'].items(): assert tuple(ij) == AIDX[int(j)]
    free = bx['free']
    assert sorted(free + list(fixed)) == list(range(N))
    assert all(j < len(AIDX) for j in fixed)
    EQT = Fset(p, cat)
    nE = s + 1 + len(EQT)
    log('%s: s = %d, p = %d, %s; unknowns %d a + %d b + %d d = %d, fixed %d (all a_ij: True) -> free %d; '
        'equations %d D(1) + 1 + %d E = %d' % (path, s, p, 'caterpillars' if cat else 'all trees', len(AIDX), s,
        len(DFREE), N, len(fixed), len(free), s, len(EQT), nE))
    assert len(free) == nE, 'not square'
    rad = arb(bx['radius'])
    one, zero = arb(1), arb(0)
    TR = all_trees(p, cat)
    efl = {t: arb(fmpq(1, gamma(t))) for t in all_trees(p)}
    random.seed(3)
    rtop = lambda t: arb(fmpq(random.randint(-99, 99), 37))

    def unpack(xfree):
        x = [None]*N
        for j, v in fixed.items(): x[j] = arb(v)
        for j, v in zip(free, xfree): x[j] = v
        A = {k: x[i] for i, k in enumerate(AIDX)}
        b = x[len(AIDX):len(AIDX)+s]
        dv = {t: x[len(AIDX)+s+i] for i, t in enumerate(DFREE)}
        return A, b, dv

    def system(xfree, zero, one):
        A, b, dv = unpack(xfree)
        c = [sum((A[(i, j)] for j in range(1, i)), zero) for i in range(1, s+1)]
        F = [sum((b[i-1]*A[(i, j)] for i in range(j+1, s+1)), zero) - b[j-1]*(one - c[j-1]) for j in range(1, s+1)]
        F.append(sum(b, zero) - one)
        al = rk_char(A, b, TR, zero, one)
        d = h_extend(dv, p, zero, cat, lambda t: zero)
        E = E1(al, d, p, TR, zero, one, efl)
        return F + [E[t] for t in EQT]

    mids = [arb(m) for m in bx['mid']]
    X = [m + arb(0, bx['radius']) for m in mids]
    # ---- (a) all conditions on all trees on the box X ----
    A, b, dv = unpack(X)
    c = [sum((A[(i, j)] for j in range(1, i)), zero) for i in range(1, s+1)]
    D1 = [sum((b[i-1]*A[(i, j)] for i in range(j+1, s+1)), zero) - b[j-1]*(1 - c[j-1]) for j in range(1, s+1)]
    sb = sum(b, zero) - 1
    al = rk_char(A, b, TR, zero, one)
    d = h_extend(dv, p, zero, cat, rtop)
    Ea = E1(al, d, p, TR, zero, one, efl)
    Eb = E2(al, d, TR, zero, one, efl)
    d_alt = h_extend(dv, p, zero, cat, lambda t: arb(fmpq(random.randint(-999, 999), 11)))
    Ec = E1(al, d_alt, p, TR, zero, one, efl)
    ok = all(r.contains(0) for r in D1) and sb.contains(0)
    log('  D(1) (%d) and sum b = 1 contain 0 on X: %s' % (s, ok))
    okE = all(Ea[t].contains(0) for t in TR); okE2 = all(Eb[t].contains(0) for t in TR)
    okE3 = all(Ec[t].contains(0) for t in TR)
    mx = max(abs(Ea[t]).upper() for t in TR) if TR else None
    nk = sum(1 for t in TR if size(t) >= 3 and rootdeg(t) == 1)
    log('  E1 = d.alpha - e.d contains 0 on all %d trees |t| <= %d (%d of them root degree 1, not in the system): %s;'
        ' max |E1| <= %s' % (len(TR), p, nk, okE, mx.str(3, radius=False)))
    log('  E2 = alpha - dinv.e.d contains 0 on all %d trees: %s;  E1 with other random d on order-%d trees: %s'
        % (len(TR), okE2, p, okE3))
    assert ok and okE and okE2 and okE3
    # data: c, b nonzero, classical order
    log('  c = %s' % ', '.join(ci.mid().str(8, radius=False) for ci in c))
    log('  all b_i exclude 0: %s; c_s - 1 contains 0: %s' % (all(not bi.contains(0) for bi in b), (c[-1]-1).contains(0)))
    cl = 0
    for n in range(1, p+1):
        if all((al[t] - efl[t]).contains(0) for t in trees(n) if not cat or caterpillar(t)): cl = n
        else: break
    excl = [t for t in trees(cl+1) if (not cat or caterpillar(t)) and not (al[t]-efl[t]).contains(0)]
    log('  classical order (on %s) = %d; order-%d conditions excluding 0: %d' % ('caterpillars' if cat else 'trees', cl, cl+1, len(excl)))
    # ---- (b) negative controls on the box ----
    if do_neg:
        # shift one free a_ij by 1e-50 (well outside X): some condition must exclude 0
        k = next(i for i, j in enumerate(free) if j < len(AIDX))
        Xs = list(X); Xs[k] = Xs[k] + arb('1e-50')
        Fs = system(Xs, zero, one)
        log('  negative control: free coordinate %s shifted by 1e-50: equations excluding 0: %d of %d' %
            (AIDX[free[k]], sum(1 for f in Fs if not f.contains(0)), len(Fs)))
        dbad = dict(d); tb = next(t for t in DFREE); dbad[tb] = dbad[tb] + arb('1e-40')
        Eb2 = E1(al, dbad, p, TR, zero, one, efl)
        log('  negative control: d(%s) + 1e-40: E1 excludes 0 on %d trees' % (tb, sum(1 for t in TR if not Eb2[t].contains(0))))
    # ---- (c) own Krawczyk test ----
    if do_kraw:
        n = len(free)
        def jac(pts):
            xs = [Dual(v, [one if k == i else zero for k in range(n)]) for i, v in enumerate(pts)]
            F = system(xs, Dual(zero), Dual(one))
            J = []
            for f in F:
                J.append(f.g if f.g is not None else [zero]*n)
            return [f.v for f in F], J
        Fx = system(mids, zero, one)
        Fd, Jm = jac(mids)
        assert all((a - b_).contains(0) for a, b_ in zip(Fd, Fx))
        # control of the forward-mode Jacobian: central differences, h = 1e-120, every column
        h = arb('1e-120'); worst = arb(0)
        for k in range(n):
            xp = list(mids); xp[k] = xp[k] + h; xm = list(mids); xm[k] = xm[k] - h
            Fp, Fm = system(xp, zero, one), system(xm, zero, one)
            for i in range(n):
                dif = abs((Fp[i] - Fm[i]) / (2*h) - Jm[i][k]).upper()
                if dif > worst: worst = dif
        log('  Jacobian control: max |central difference (h = 1e-120) - forward-mode J| over all %d x %d entries <= %s'
            % (n, n, worst.str(3, radius=False)))
        assert worst < arb('1e-100')
        _, JX = jac(X)
        Ym = arb_mat([[x.mid() for x in row] for row in Jm]).inv()
        Y = arb_mat([[Ym[i, j].mid() for j in range(n)] for i in range(n)])
        Fv = arb_mat([[f] for f in Fx])
        I = arb_mat([[1 if i == j else 0 for j in range(n)] for i in range(n)])
        M = I - Y * arb_mat(JX)
        R = arb_mat([[arb(0, bx['radius'])] for _ in range(n)])
        Kd = -(Y * Fv) + M * R            # K - xcheck
        okK = all(abs(Kd[i, 0]) < rad for i in range(n))
        normM = max(sum(abs(M[i, j]).upper() for j in range(n)) for i in range(n))
        maxK = max(abs(Kd[i, 0]).upper() for i in range(n))
        log('  own Krawczyk test on X (n = %d, r = %s): K subset of int X: %s; ||I - Y J(X)||_inf <= %s; '
            'max |K - mid| <= %s' % (n, bx['radius'], okK, normM.str(3, radius=False), maxK.str(3, radius=False)))
        assert okK
        if do_neg:
            # Krawczyk on a box shifted by 1e-58 in one coordinate (the zero is then outside): must fail
            sh = list(mids); sh[0] = sh[0] + arb('1e-58')
            Fx2 = system(sh, zero, one)
            Kd2 = -(Y * arb_mat([[f] for f in Fx2])) + M * R
            ok2 = all(abs(Kd2[i, 0]) < rad for i in range(n))
            log('  negative control: Krawczyk on the box shifted by 1e-58 in coordinate 0: passes: %s' % ok2)
            assert not ok2
    log('  time %.1f s' % (time.time() - T0))

if __name__ == '__main__':
    if sys.argv[1] == 'controls':
        controls()
    else:
        box_check(sys.argv[2], '--krawczyk' in sys.argv, '--neg' in sys.argv)
