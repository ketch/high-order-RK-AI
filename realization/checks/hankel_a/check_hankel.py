"""Checker A of realization/effective_order/hankel/NOTES.md (2026-12-11).
Independent checks of the [P] statements.  Usage: python3 check_hankel.py <part> ...   (parts A..G, or 'all').
Imports catlib.py from the folder under check only where stated (A uses it as the object under test).
"""
import sys, os, random, math
from fractions import Fraction as F
from itertools import product as iproduct

HERE = os.path.dirname(os.path.abspath(__file__))
HK = os.path.join(HERE, '..', '..', 'effective_order', 'hankel')
EO = os.path.join(HERE, '..', '..', 'effective_order')
sys.path.insert(0, HK)
sys.path.insert(0, EO)
import catlib as L          # object under test
from catlib import Mod
import trees as T           # ../../effective_order/trees.py (general trees)


def words_exact(n):
    return [''.join(x) for x in iproduct('AC', repeat=n)]


def words_upto(n):
    return [w for l in range(n + 1) for w in words_exact(l)]


def canon_cols(k):
    """column words |v| <= k, one per distinct column (last letter A, or empty)"""
    return [v for v in words_upto(k) if not v.endswith('C')]


def nA(w):
    return w.count('A')


# ------------------------------------------------------------------ generic exact rank (Fractions)
def rank_q(M):
    M = [list(r) for r in M if any(x != 0 for x in r)]
    if not M:
        return 0
    nr, nc = len(M), len(M[0])
    r = 0
    for c in range(nc):
        piv = next((i for i in range(r, nr) if M[i][c] != 0), None)
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        for i in range(r + 1, nr):
            if M[i][c] != 0:
                f = M[i][c] / M[r][c]
                M[i] = [a - f * b for a, b in zip(M[i], M[r])]
        r += 1
        if r == nr:
            break
    return r


# ------------------------------------------------------------------ A: conjugate satisfies the definition
def to_tree(t):
    def sub(i):
        ch = [()] * t[i]
        if i < len(t) - 1:
            ch.append(sub(i + 1))
        return tuple(sorted(ch))
    return sub(0)


def part_A(p=8, seed=11):
    """gamma = catlib.conjugate(beta) must satisfy (gamma*beta)(t) = (beta*e)(t) on all caterpillars of order <= p,
    with the product taken from trees.py (general trees; caterpillars are closed under cuts)."""
    rng = random.Random(seed)
    beta = {t: F(0) for t in L.all_cats(p)}
    for n in range(2, p + 1):          # also random at order p (it must cancel)
        for t in L.cats_of_order(n):
            beta[t] = F(rng.randint(-9, 9), rng.randint(1, 9))
    g = L.conjugate(beta, p)
    tb = {to_tree(c): v for c, v in beta.items()}
    tg = {to_tree(c): v for c, v in g.items()}
    te = {to_tree(c): F(1, T.gamma(to_tree(c))) for c in L.all_cats(p)}
    tb[()] = F(0); tg[()] = F(1); te[()] = F(1)   # one-vertex tree in trees.py is ()
    bad = 0
    for c in L.all_cats(p):
        t = to_tree(c)
        lhs = T.product_char(tg, tb, t)
        rhs = T.product_char(tb, te, t)
        if lhs != rhs:
            bad += 1
    # tall-tree invariance
    tall = all(g[L.word_tree('A' * m)] == F(1, math.factorial(m + 1)) for m in range(p))
    print('A: alpha*beta = beta*e on %d caterpillars of order <= %d: %s; tall-tree values 1/(m+1)!: %s'
          % (len(L.all_cats(p)), p, 'OK' if bad == 0 else '%d FAILURES' % bad, tall))


# ------------------------------------------------------------------ B: B-SS triangular block on caterpillars
def leaves_removed(c):
    """multiset of caterpillars obtained by removing one terminal (non-root) vertex of caterpillar c"""
    t = to_tree(c)
    out = {}
    def rec(t, path):
        pass
    # work with general trees (trees.py tuples): remove each leaf
    def remove(t):
        res = []
        for i, ch in enumerate(t):
            if ch == ():
                res.append(tuple(sorted(t[:i] + t[i + 1:])))
            else:
                for sub in remove(ch):
                    res.append(tuple(sorted(t[:i] + (sub,) + t[i + 1:])))
        return res
    for u in remove(t):
        out[u] = out.get(u, 0) + 1
    return out


def part_B(nmax=12):
    """Rows: C-leading caterpillars of order n (root has a leaf child); columns: caterpillars of order n-1;
    entry N(t,u) = number of leaves of t whose removal gives u.  Butcher-Sanz-Serna p. 108-109: this is the
    (negated) linear block; check full rank.  Also compare with the Jacobian of catlib.conjugate at beta=0."""
    for n in range(3, nmax + 1):
        rows = sorted({L.word_tree(w) for w in words_exact(n - 1) if w[0] == 'C'})
        cols = [to_tree(c) for c in L.cats_of_order(n - 1)]
        M = []
        for c in rows:
            d = leaves_removed(c)
            M.append([F(d.get(u, 0)) for u in cols])
        print('B: order %2d: %4d C-leading rows, %4d columns, rank %d' % (n, len(rows), len(cols), rank_q(M)))
    # Jacobian comparison at n = 6 (dual numbers from classical_locus.py)
    from classical_locus import Dual
    n = 6
    rows = sorted({L.word_tree(w) for w in words_exact(n - 1) if w[0] == 'C'})
    ok = True
    for c0 in L.cats_of_order(n - 1):
        beta = {t: Dual(0, 1 if t == c0 else 0) for t in L.all_cats(n)}
        g = L.conjugate(beta, n, one=Dual(1), zero=Dual(0))
        for c in rows:
            if g[c].b != -leaves_removed(c).get(to_tree(c0), 0):
                ok = False
    print('B: Jacobian of conjugate at beta=0 equals -N on C-leading rows (n=6):', ok)


# ------------------------------------------------------------------ C: the stability block
def part_C(qmax=20):
    """det (1/(i+m+1)!)_{i,m=0..q} != 0; it is the Gram matrix <(1-t)^i/i!, t^m/m!> on [0,1]."""
    res = []
    for q in range(qmax + 1):
        M = [[F(1, math.factorial(i + m + 1)) for m in range(q + 1)] for i in range(q + 1)]
        res.append(rank_q(M) == q + 1)
        # Gram identity check on entries
        for i in range(q + 1):
            for m in range(q + 1):
                # int_0^1 (1-t)^i t^m dt = i! m!/(i+m+1)!
                assert F(math.factorial(i) * math.factorial(m), math.factorial(i + m + 1)) / (math.factorial(i) * math.factorial(m)) == M[i][m]
    print('C: stability block nonsingular for q = 0..%d: %s' % (qmax, all(res)))


# ------------------------------------------------------------------ D: beta = 0: profile and W exactly
def poly_row(u):
    """row polynomial of b u (coefficients in t, list), A -> J*(P)(t) = int_t^1 P, C -> t P"""
    P = [F(1)]
    for ch in u:
        if ch == 'C':
            P = [F(0)] + P
        else:
            # int_t^1 sum p_i s^i ds = sum p_i (1 - t^(i+1))/(i+1)
            Q = [F(0)] * (len(P) + 1)
            for i, x in enumerate(P):
                Q[0] += x / (i + 1)
                Q[i + 1] -= x / (i + 1)
            P = Q
    return P


def poly_col(v):
    Q = [F(1)]
    for ch in reversed(v):
        if ch == 'C':
            Q = [F(0)] + Q
        else:
            Q = [F(0)] + [x / (i + 1) for i, x in enumerate(Q)]
    return Q


def pair(P, Q):
    return sum(x * y / (i + j + 1) for i, x in enumerate(P) for j, y in enumerate(Q))


def basis_rows(vecs, dim):
    M = [list(v) + [F(0)] * (dim - len(v)) for v in vecs]
    # row echelon, return basis rows
    M = [r for r in M if any(x != 0 for x in r)]
    out = []
    r = 0
    nr = len(M)
    for c in range(dim):
        piv = next((i for i in range(r, nr) if M[i][c] != 0), None)
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        for i in range(r + 1, nr):
            if M[i][c] != 0:
                f = M[i][c] / M[r][c]
                M[i] = [a - f * b for a, b in zip(M[i], M[r])]
        r += 1
    return M[:r]


def e_block_rank(rows, cols, dim):
    Br = basis_rows([poly_row(u) for u in rows], dim)
    Bc = basis_rows([poly_col(v) for v in cols], dim)
    if not Br or not Bc:
        return 0
    return rank_q([[pair(P, Q) for Q in Bc] for P in Br])


def part_D(pmax=10):
    # sanity: pairing reproduces e
    e = L.exact(6)
    assert all(pair(poly_row(u), poly_col(v)) == e[L.word_tree(u + v)] for u in words_upto(3) for v in words_upto(2))
    for p in range(5, pmax + 1):
        dim = p + 1
        prof_ok = all(e_block_rank(words_upto(j), canon_cols(k), dim) == min(j, k) + 1
                      for j in range(p) for k in range(p - j))
        cache = {}
        def r(J, K, a, a2):
            key = (J, K, a, a2)
            if key not in cache:
                rows = [u for u in words_upto(J) if nA(u) >= a]
                cols = [v for v in canon_cols(K) if a2 == 0 or (v and nA(v) >= a2)]
                cache[key] = e_block_rank(rows, cols, dim) if rows and cols else 0
            return cache[key]
        best = (0, None)
        for a in range(p):
            for a2 in range(p - a):
                for j in range(a, p):
                    for k in range(a2, p - j):
                        rjk = r(j, k, a, a2)
                        for j1 in range(j, p - k):
                            for k1 in range(k, p - j):
                                val = a + a2 + r(j1, k, a, a2) + r(j, k1, a, a2) - rjk
                                if val > best[0]:
                                    best = (val, (a, a2, j, k, j1, k1))
        print('D: p=%2d beta=0: classical profile exact: %s; W(e) = %d at %s (exact over Q)' % (p, prof_ok, best[0], best[1]))


# ------------------------------------------------------------------ E: Lemma W on explicit tableaux
def tab_gamma(A, b, s, p, zero, one):
    """gamma(t_w) = b w 1 for words |w| <= p-1 (keyed by canonical caterpillar); checks consistency."""
    cols = {'': [one] * s}
    for l in range(1, p):
        for w in words_exact(l):
            x = cols[w[1:]]
            if w[0] == 'A':
                y = [sum((A[i][j] * x[j] for j in range(i)), zero) for i in range(s)]
            else:
                c = [sum((A[i][j] for j in range(i)), zero) for i in range(s)]
                y = [c[i] * x[i] for i in range(s)]
            cols[w] = y
    gam = {}
    for w, x in cols.items():
        v = sum((b[i] * x[i] for i in range(s)), zero)
        t = L.word_tree(w)
        if t in gam:
            assert gam[t] == v
        gam[t] = v
    return gam, cols


def window_bound_q(gam, p, rankf):
    from tri_bound import window_bound
    return window_bound(gam, p, rankf)


def support_check(A, b, s, p, zero, one):
    """rows b u vanish on the last #A(u) stages; columns v1 (v ending in A) vanish on the first #A(v) stages."""
    _, cols = tab_gamma(A, b, s, p, zero, one)
    ok = True
    for v, x in cols.items():
        if v and v.endswith('A'):
            m = min(nA(v), s)
            ok &= all(x[i] == zero for i in range(m))
    rows = {'': list(b)}
    for l in range(1, p):
        for u in words_exact(l):
            y = rows[u[:-1]]
            if u[-1] == 'A':
                z = [sum((y[i] * A[i][j] for i in range(s)), zero) for j in range(s)]
            else:
                c = [sum((A[i][j] for j in range(i)), zero) for i in range(s)]
                z = [y[i] * c[i] for i in range(s)]
            rows[u] = z
            m = min(nA(u), s)
            ok &= all(z[s - 1 - i] == zero for i in range(m))
    return ok


def part_E(ntrials=400, seed=3):
    rng = random.Random(seed)
    stats = {'tests': 0, 'viol': 0, 'viol_explained': 0, 'support_fail': 0}
    examples = []
    for trial in range(ntrials):
        prime = rng.choice([2, 3, 5, 7, 2 ** 61 - 1])
        Mod.P = prime
        s = rng.randint(1, 7)
        p = rng.randint(3, 7)
        dens = rng.choice([0.3, 0.6, 1.0])
        zero, one = Mod(0), Mod(1)
        A = [[Mod(rng.randrange(prime)) if (j < i and rng.random() < dens) else Mod(0) for j in range(s)] for i in range(s)]
        b = [Mod(rng.randrange(prime)) if rng.random() < max(dens, 0.5) else Mod(0) for i in range(s)]
        if not support_check(A, b, s, p, zero, one):
            stats['support_fail'] += 1
        gam, _ = tab_gamma(A, b, s, p, zero, one)
        W, arg = window_bound_q(gam, p, L.rank_mod)
        stats['tests'] += 1
        if W > s:
            stats['viol'] += 1
            a, a2 = arg[0], arg[1]
            if a + a2 > s:
                stats['viol_explained'] += 1
            if len(examples) < 3:
                examples.append((prime, s, p, W, arg))
        # corrected version: restrict to tuples with a + a' <= s
    Mod.P = 2 ** 61 - 1
    print('E: random explicit tableaux over F_2, F_3, F_5, F_7, F_(2^61-1):', stats)
    for ex in examples:
        print('E:   violation example (prime, s, p, W, (a,a\',j,k,j1,k1)) =', ex)
    # minimal counterexample over Q: s = 1, A = 0, b = 1
    p = 4
    gam, _ = tab_gamma([[F(0)]], [F(1)], 1, p, F(0), F(1))
    W, arg = window_bound_q(gam, p, rank_q)
    print('E: s=1, A=(0), b=(1), p=%d: W = %d at %s (violates s >= W)' % (p, W, arg))


def part_E2(ntrials=300, seed=5):
    """Lemma W restricted to tuples with a + a' <= s (the corrected statement), random tableaux, small fields."""
    rng = random.Random(seed)
    viol = 0
    n = 0
    for trial in range(ntrials):
        prime = rng.choice([2, 3, 5, 7, 2 ** 61 - 1])
        Mod.P = prime
        s = rng.randint(1, 7)
        p = rng.randint(3, 7)
        dens = rng.choice([0.3, 0.6, 1.0])
        A = [[Mod(rng.randrange(prime)) if (j < i and rng.random() < dens) else Mod(0) for j in range(s)] for i in range(s)]
        b = [Mod(rng.randrange(prime)) if rng.random() < max(dens, 0.5) else Mod(0) for i in range(s)]
        gam, _ = tab_gamma(A, b, s, p, Mod(0), Mod(1))
        # recompute W with a + a' <= s
        cache = {}
        def r(J, K, a, a2):
            key = (J, K, a, a2)
            if key not in cache:
                rows = [u for u in words_upto(J) if nA(u) >= a]
                cols = [v for v in canon_cols(K) if a2 == 0 or (v and nA(v) >= a2)]
                cache[key] = L.rank_mod([[gam[L.word_tree(u + v)] for v in cols] for u in rows]) if rows and cols else 0
            return cache[key]
        best = 0
        for a in range(p):
            for a2 in range(p - a):
                if a + a2 > s:
                    continue
                for j in range(a, p):
                    for k in range(a2, p - j):
                        rjk = r(j, k, a, a2)
                        for j1 in range(j, p - k):
                            for k1 in range(k, p - j):
                                best = max(best, a + a2 + r(j1, k, a, a2) + r(j, k1, a, a2) - rjk)
        n += 1
        if best > s:
            viol += 1
            print('E2: VIOLATION', prime, s, p, best)
    Mod.P = 2 ** 61 - 1
    print('E2: corrected Lemma W (a + a\' <= s): %d tableaux, %d violations' % (n, viol))


# ------------------------------------------------------------------ F: generalized growth lemma
def span_basis_mod(vecs, s):
    """row-reduced basis (list of lists of ints) of the span of vectors (lists of Mod)"""
    P = Mod.P
    M = [[x.v for x in v] for v in vecs]
    out = []
    piv = []
    for v in M:
        v = v[:]
        for (pc, bv) in zip(piv, out):
            if v[pc]:
                f = v[pc]
                v = [(x - f * y) % P for x, y in zip(v, bv)]
        nz = next((i for i, x in enumerate(v) if x), None)
        if nz is None:
            continue
        iv = pow(v[nz], P - 2, P)
        v = [x * iv % P for x in v]
        # reduce others
        out2 = []
        for (pc, bv) in zip(piv, out):
            if bv[nz]:
                f = bv[nz]
                bv = [(x - f * y) % P for x, y in zip(bv, v)]
            out2.append(bv)
        out = out2 + [v]
        piv = piv + [nz]
    return out


def dim_span(vecs, s):
    return len(span_basis_mod(vecs, s))


def part_F(ntrials=200, seed=7):
    """For explicit tableaux (eta = 1): E_l = span{w1 : |w| <= l}, F'_l = {x in E_l : b u x = 0, |u| <= p-1-l}.
    Check dim E_l = r(p-1-l, l) + dim F'_l, F'_l in F'_(l+1), A F'_l and C F'_l in F'_(l+1); and, when the rows
    b w (all words) span K^s and the columns w 1 span K^s (the consequence of minimality used), that F'_j != 0
    implies F'_j != F'_(j+1) for j <= p-2.  Positive control: a tableau with a b-invisible stage."""
    rng = random.Random(seed)
    P = 2 ** 61 - 1
    Mod.P = P
    nstall_full = 0
    nstall_nonfull = 0
    nchk = 0
    nmeaningful = [0]
    for trial in range(ntrials + 1):
        if trial < ntrials:
            s = rng.randint(2, 7)
            p = rng.randint(3, 8)
            # mix: generic, sparse, and tableaux that realize the exact flow partially are hard; use random
            A = [[Mod(rng.randrange(P)) if (j < i and rng.random() < 0.7) else Mod(0) for j in range(s)] for i in range(s)]
            b = [Mod(rng.randrange(P)) for i in range(s)]
            if rng.random() < 0.3:      # make the last stage invisible to b (non-minimal)
                b[-1] = Mod(0)
        else:
            s, p = 3, 6                   # control: last stage with b_s = 0 and nothing feeding from it
            A = [[Mod(0)] * 3, [Mod(1), Mod(0), Mod(0)], [Mod(2), Mod(3), Mod(0)]]
            b = [Mod(1), Mod(5), Mod(0)]
        gam, cols = tab_gamma(A, b, s, p, Mod(0), Mod(1))
        c = [sum((A[i][j] for j in range(i)), Mod(0)) for i in range(s)]
        # rows b u for |u| <= p-1
        rows = {'': list(b)}
        for l in range(1, p):
            for u in words_exact(l):
                y = rows[u[:-1]]
                if u[-1] == 'A':
                    rows[u] = [sum((y[i] * A[i][j] for i in range(s)), Mod(0)) for j in range(s)]
                else:
                    rows[u] = [y[i] * c[i] for i in range(s)]
        full_cols = dim_span([cols[w] for w in cols], s) == s     # words up to p-1 (enough: spans stabilize by s-1)
        full_rows = dim_span([rows[u] for u in rows], s) == s
        dims = []
        Fl_prev = None
        for l in range(0, p):
            El = [cols[w] for w in words_upto(l)]
            dE = dim_span(El, s)
            rr = [rows[u] for u in words_upto(p - 1 - l)]
            # Hankel rank r(p-1-l, l) from gamma
            H = [[gam[L.word_tree(u + v)] for v in canon_cols(l)] for u in words_upto(p - 1 - l)]
            rk = L.rank_mod(H)
            # F'_l = kernel of E_l -> (b u x): compute basis of E_l, then null combos
            B = span_basis_mod(El, s)
            Bm = [[Mod(x) for x in v] for v in B]
            G = [[sum((ru[i] * v[i] for i in range(s)), Mod(0)) for v in Bm] for ru in rr]   # |rr| x dimE
            # kernel of G (columns indexed by basis vectors)
            from profiles import nullspace_mod
            ker = nullspace_mod([[x.v for x in row] for row in G], len(Bm)) if Bm else []
            Fl = [[sum((Mod(cf[t]) * Bm[t][i] for t in range(len(Bm))), Mod(0)) for i in range(s)] for cf in ker]
            dF = dim_span(Fl, s) if Fl else 0
            assert dE == rk + dF, (dE, rk, dF)
            if Fl_prev is not None:
                # inclusion and A, C invariance into F'_l
                for x in Fl_prev:
                    Ax = [sum((A[i][j] * x[j] for j in range(i)), Mod(0)) for i in range(s)]
                    Cx = [c[i] * x[i] for i in range(s)]
                    for y in (x, Ax, Cx):
                        assert dim_span(Fl + [y], s) == dF, 'inclusion/invariance fails'
            dims.append(dF)
            Fl_prev = Fl
            nchk += 1
        stall = any(dims[j] > 0 and dims[j] == dims[j + 1] for j in range(0, p - 1))
        if full_rows and any(dims[j] > 0 for j in range(0, p - 1)):
            nmeaningful[0] += 1
        if stall and full_rows:
            nstall_full += 1
            print('F: STALL with full row span: s=%d p=%d dims=%s' % (s, p, dims))
        if stall and not full_rows:
            nstall_nonfull += 1
        if trial == ntrials:
            print('F: control (b-invisible last stage, s=3, p=6): dims F\'_l =', dims, 'full rows:', full_rows, 'stall:', stall)
    print('F: %d (tableau, l) checks of dim E_l = r + dim F\'_l, inclusion, A/C-invariance: all OK' % nchk)
    print('F: stalls F\'_j = F\'_(j+1) != 0 with full row span: %d; without full row span: %d' % (nstall_full, nstall_nonfull))
    print('F: tableaux with full row span and some F\'_j != 0 (j <= p-2), where the growth claim is tested: %d'
          % nmeaningful[0])


# ------------------------------------------------------------------ G: D(1) + D(2) as tableau identities
def part_G():
    import sympy as sp
    for s in (3, 4, 5):
        a = {(i, j): sp.Symbol('a%d%d' % (i, j)) for i in range(1, s + 1) for j in range(1, i)}
        b = [sp.Symbol('b%d' % i) for i in range(1, s + 1)]
        A = sp.Matrix(s, s, lambda i, j: a[(i + 1, j + 1)] if j < i else 0)
        c = [sum(A[i, j] for j in range(s)) for i in range(s)]
        eqs = []
        for k in (1, 2):
            for j in range(s):
                eqs.append(sp.expand(sum(b[i] * c[i] ** (k - 1) * A[i, j] for i in range(s)) - b[j] * (1 - c[j] ** k) / k))
        target = b[s - 1] * a[(s, s - 1)]
        # target^2 in the ideal?  certificate from the proof:
        # (1) col s, k=1:  E1s = -b_s(1-c_s)
        # (2) col s-1:    E1 = b_s a - b_{s-1}(1-c_{s-1}),  E2 = b_s c_s a - b_{s-1}(1-c_{s-1}^2)/2
        E1s = eqs[s - 1]; E1 = eqs[s - 2]; E2 = eqs[s + s - 2]
        bs, bm, cm, al = b[s - 1], b[s - 2], c[s - 2], a[(s, s - 1)]
        # b_s a - b_s c_s a = a * b_s (1 - c_s) = -a*E1s
        # so  b_{s-1}(1-c_{s-1}) - b_{s-1}(1-c_{s-1}^2)/2 = (E2 - E1) + (b_s a - b_s c_s a) = E2 - E1 - a E1s
        lhs = sp.expand(bm * (1 - cm) ** 2 / 2)
        cert1 = sp.expand(E2 - E1 - al * E1s)
        ok1 = sp.simplify(lhs - cert1) == 0
        # target = E1 + b_{s-1}(1-c_{s-1});  target^2 = E1*(target + b_{s-1}(1-c_{s-1})) + b_{s-1}^2 (1-c_{s-1})^2
        cert2 = sp.expand(E1 * (target + bm * (1 - cm)) + 2 * bm * cert1)
        ok2 = sp.expand(target ** 2 - cert2) == 0
        print('G: s=%d: b_(s-1)(1-c_(s-1))^2/2 = E2 - E1 - a E1s: %s; (b_s a_(s,s-1))^2 in ideal (explicit certificate): %s'
              % (s, ok1, ok2))


if __name__ == '__main__':
    parts = sys.argv[1:] or ['all']
    if 'all' in parts:
        parts = ['A', 'B', 'C', 'D', 'E', 'E2', 'F', 'G']
    for x in parts:
        globals()['part_' + x]()
