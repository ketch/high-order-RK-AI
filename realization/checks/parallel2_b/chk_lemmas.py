"""Independent checker B (2026-12-11): exact tests of Lemmas 3.1, 3.2, 3.3, 3.6 of realization/parallel/NOTES2.md.

All arithmetic over Q (sympy Rational / Matrix). Levels: lev(1) = 0, lev(i) = 1 + max lev(j) over a_ij != 0.
"""
import itertools, random
from fractions import Fraction as Fr
import sympy as sp

R = sp.Rational


def levels(A):
    s = A.shape[0]
    lev = [0] * s
    for i in range(s):
        d = [lev[j] for j in range(i) if A[i, j] != 0]
        lev[i] = 1 + max(d) if d else 0
    return lev


def random_tableau(sizes, rng, dens=0.6, rng_int=3):
    """Explicit A whose longest-chain level sizes are `sizes`; entries small integers / 2."""
    lev = sum(([L] * n for L, n in enumerate(sizes)), [])
    s = len(lev)
    A = sp.zeros(s, s)
    for i in range(s):
        if lev[i] == 0:
            continue
        prev = [j for j in range(i) if lev[j] == lev[i] - 1]
        A[i, rng.choice(prev)] = R(rng.choice([x for x in range(-rng_int, rng_int + 1) if x]), 2)
        for j in range(i):
            if lev[j] < lev[i] and A[i, j] == 0 and rng.random() < dens:
                A[i, j] = R(rng.randint(-rng_int, rng_int), 2)
    assert levels(A) == lev, (levels(A), lev)
    return A, lev


def words(maxlen):
    for n in range(maxlen + 1):
        for w in itertools.product('AC', repeat=n):
            yield ''.join(w)


def apply_word(w, A, C, x):
    for ch in reversed(w):
        x = (A if ch == 'A' else C) * x
    return x


def rapply_word(y, w, A, C):
    for ch in w:
        y = y * (A if ch == 'A' else C)
    return y



def col_closure(A, C, eta):
    """Basis (as a matrix) of span{w eta}: smallest A,C-invariant subspace containing eta."""
    basis = [eta]
    M = eta
    queue = [eta]
    while queue:
        v = queue.pop()
        for X in (A, C):
            u = X * v
            N = sp.Matrix.hstack(M, u)
            if N.rank() > M.rank():
                M = N
                queue.append(u)
    return M


def row_closure(b, A, C):
    M = b
    queue = [b]
    while queue:
        v = queue.pop()
        for X in (A, C):
            u = v * X
            N = sp.Matrix.vstack(M, u)
            if N.rank() > M.rank():
                M = N
                queue.append(u)
    return M


# ------------------------------------------------------------------ Lemma 3.1
def test_31(rng, ntests=300):
    bad = 0
    for _ in range(ntests):
        sizes = [1] + [rng.randint(1, 3) for _ in range(rng.randint(2, 5))]
        A, lev = random_tableau(sizes, rng)
        s = len(lev)
        D = max(lev) + 1
        for j in range(D + 1):
            x = sp.Matrix([R(rng.randint(-5, 5)) if lev[i] >= j else 0 for i in range(s)])
            y = A * x
            if any(y[i] != 0 for i in range(s) if lev[i] <= j):
                bad += 1
        for m in range(-1, D):
            y = sp.Matrix([[R(rng.randint(-5, 5)) if lev[i] <= m else 0 for i in range(s)]])
            z = y * A
            if any(z[i] != 0 for i in range(s) if lev[i] > m - 1):
                bad += 1
    print('Lemma 3.1: %d random tableaux, violations %d' % (ntests, bad))


# ------------------------------------------------------------------ spaces F_l
def mu_col(j, A, C, eta):
    return A * C ** (j - 1) * eta - C ** j * eta / j


def F_space(l, A, C, eta):
    cols = []
    for j in range(2, l + 1):
        m = mu_col(j, A, C, eta)
        for w in words(l - j):
            cols.append(apply_word(w, A, C, m))
    return sp.Matrix.hstack(*cols) if cols else sp.zeros(A.shape[0], 0)


def in_span(M, v):
    if M.shape[1] == 0:
        return all(x == 0 for x in v)
    return M.rank() == sp.Matrix.hstack(M, v).rank()


# ------------------------------------------------------------------ Lemma 3.2
def test_32(rng, ntests=60):
    bad_mem = bad_nz = checked = 0
    for _ in range(ntests):
        sizes = [1] + [rng.randint(1, 2) for _ in range(rng.randint(2, 4))]
        A, lev = random_tableau(sizes, rng)
        s = len(lev)
        one = sp.ones(s, 1)
        c = A * one
        C = sp.diag(*c)
        for l in sorted(set(lev)):
            r = A ** (l + 1) * one - C ** (l + 1) * one / sp.factorial(l + 1)
            if not in_span(F_space(l + 1, A, C, one), r):
                bad_mem += 1
            for i in range(s):
                if lev[i] == l and c[i] != 0:
                    checked += 1
                    if r[i] != -c[i] ** (l + 1) / sp.factorial(l + 1) or r[i] == 0:
                        bad_nz += 1
    print('Lemma 3.2 (eta = 1): %d tableaux, r in F_{l+1} failures %d, stages checked %d, r_i != -c_i^(l+1)/(l+1)! or 0: %d'
          % (ntests, bad_mem, checked, bad_nz))
    # generalized tableau with eta_i = 0 at a stage with c_i != 0: the conclusion needs eta_i != 0
    A = sp.Matrix([[0, 0, 0], [1, 0, 0], [1, -1, 0]])
    eta = sp.Matrix([1, 1, 0])
    C = sp.diag(0, 1, 1)
    assert A * eta == C * eta
    lev = levels(A)
    r = A ** 3 * eta - C ** 3 * eta / 6
    F3 = F_space(3, A, C, eta)
    print('  generalized example A=[[0,0,0],[1,0,0],[1,-1,0]], C=diag(0,1,1), eta=(1,1,0): A eta = C eta, levels', lev,
          '; stage 3: level 2, c_3 = 1, r = A^3 eta - C^3 eta/6 =', list(r), '(r_3 = 0 because eta_3 = 0);',
          'r in F_3:', in_span(F3, r), '; F_3 basis:', [list(v) for v in F3.columnspace()])


# ------------------------------------------------------------------ Lemma 3.3
def adapted_column_basis(A, C, eta, lev, rng, randomize=True):
    s = A.shape[0]
    D = max(lev) + 1
    U = col_closure(A, C, eta)
    cvals = sorted(set(C[i, i] for i in range(s)))
    basis, glev = [], []
    for j in range(D - 1, -1, -1):
        for lam in cvals:
            Pl = sp.diag(*[1 if C[i, i] == lam else 0 for i in range(s)])
            # U_j^lam = (P_lam U) cap V_{>=j}: vectors P_lam U z with zero entries on levels < j
            M = Pl * U
            rows_low = [i for i in range(s) if lev[i] < j]
            if rows_low:
                N = M.extract(rows_low, list(range(M.shape[1]))).nullspace()
                Ujl = [M * z for z in N]
            else:
                Ujl = [M[:, k] for k in range(M.shape[1])]
            Ujl = [v for v in Ujl if any(v)]
            have = [v for v, g in zip(basis, glev) if all(v[i] == 0 for i in range(s) if C[i, i] != lam)]
            cur = sp.Matrix.hstack(*have) if have else sp.zeros(s, 0)
            r0 = cur.rank() if have else 0
            target = sp.Matrix.hstack(*Ujl).rank() if Ujl else 0
            tries = 0
            while r0 < target:
                tries += 1
                if randomize:
                    v = sum((R(rng.randint(-3, 3)) * u for u in Ujl), sp.zeros(s, 1))
                else:
                    v = Ujl[tries - 1]
                new = sp.Matrix.hstack(cur, v) if cur.shape[1] else v
                if new.rank() > r0:
                    basis.append(v)
                    glev.append(j)
                    cur, r0 = new, r0 + 1
    P = sp.Matrix.hstack(*basis)
    order = sorted(range(len(basis)), key=lambda k: glev[k])
    P = P[:, order]
    glev = [glev[k] for k in order]
    return U, P, glev


def test_33_case(A, eta, b, rng, name, randomize=True, verbose=False):
    s = A.shape[0]
    assert eta is None  # classical tableaux only: eta = 1, C = diag(A 1)
    eta = sp.ones(s, 1)
    C = sp.diag(*(A * sp.ones(s, 1)))
    lev = levels(A)
    D = max(lev) + 1
    n = [lev.count(L) for L in range(D)]
    U, P, g = adapted_column_basis(A, C, eta, lev, rng, randomize)
    m = P.shape[1]
    Pinv = (P.T * P).inv() * P.T
    Am = Pinv * A * P
    Cm = Pinv * C * P
    assert P * Am == A * P and P * Cm == C * P
    etam = Pinv * eta
    assert P * etam == eta
    bm = b * P
    ok_grad = all(Am[i, k] == 0 or g[k] < g[i] for i in range(m) for k in range(m))
    ok_diag = Cm == sp.diag(*[Cm[i, i] for i in range(m)])
    ok_words = all((bm * apply_word(w, Am, Cm, etam))[0] == (b * apply_word(w, A, C, eta))[0] for w in words(5))
    nprime = [g.count(L) for L in range(D)]
    chain = levels(Am)
    chain_sizes = [chain.count(L) for L in range(max(chain) + 1)]
    ok_n = all(nprime[L] <= n[L] for L in range(D))
    ok_chain = len(chain_sizes) <= D and all(chain_sizes[L] <= n[L] for L in range(len(chain_sizes)))
    if verbose or not (ok_grad and ok_diag and ok_words and ok_n):
        print('  %s: n=%s dimU=%d graded sizes n\'=%s chain-level sizes of A\'=%s; A\' respects grading %s, C\' diagonal %s, '
              'b w eta preserved (|w|<=5) %s' % (name, n, m, nprime, chain_sizes, ok_grad, ok_diag, ok_words))
        if verbose:
            print('    basis (columns) P =', P.tolist(), ' grading', g)
            print('    A\' =', Am.tolist())
    return ok_grad and ok_diag and ok_words and ok_n, ok_chain


def test_33_rows(A, b, rng):
    """Row version: V = span{b w}, filtration by support on levels <= m."""
    s = A.shape[0]
    c = A * sp.ones(s, 1)
    C = sp.diag(*c)
    eta = sp.ones(s, 1)
    lev = levels(A)
    D = max(lev) + 1
    n = [lev.count(L) for L in range(D)]
    V = row_closure(b, A, C)
    cvals = sorted(set(c))
    basis, glev = [], []
    for mlev in range(D):
        for lam in cvals:
            Pl = sp.diag(*[1 if c[i] == lam else 0 for i in range(s)])
            M = V * Pl
            cols_high = [i for i in range(s) if lev[i] > mlev]
            if cols_high:
                N = M.extract(list(range(M.shape[0])), cols_high).T.nullspace()
                Vml = [z.T * M for z in N]
            else:
                Vml = [M[k, :] for k in range(M.shape[0])]
            Vml = [v for v in Vml if any(v)]
            have = [v for v in basis if all(v[i] == 0 for i in range(s) if c[i] != lam)]
            cur = sp.Matrix.vstack(*have) if have else sp.zeros(0, s)
            r0 = cur.rank() if have else 0
            target = sp.Matrix.vstack(*Vml).rank() if Vml else 0
            while r0 < target:
                v = sum((R(rng.randint(-3, 3)) * u for u in Vml), sp.zeros(1, s))
                new = sp.Matrix.vstack(cur, v) if cur.shape[0] else v
                if new.rank() > r0:
                    basis.append(v)
                    glev.append(mlev)
                    cur, r0 = new, r0 + 1
    L = sp.Matrix.vstack(*basis)
    m = L.shape[0]
    Linv = L.T * (L * L.T).inv()
    Ap = L * A * Linv
    Cp = L * C * Linv
    assert Ap * L == L * A and Cp * L == L * C
    bp = b * Linv
    assert bp * L == b
    etap = L * eta
    ok_grad = all(Ap[i, k] == 0 or glev[k] < glev[i] for i in range(m) for k in range(m))
    ok_diag = Cp == sp.diag(*[Cp[i, i] for i in range(m)])
    ok_words = all((bp * apply_word(w, Ap, Cp, etap))[0] == (b * apply_word(w, A, C, eta))[0] for w in words(5))
    nprime = [glev.count(Lv) for Lv in range(D)]
    ok_n = all(nprime[Lv] <= n[Lv] for Lv in range(D))
    return ok_grad and ok_diag and ok_words and ok_n


def test_33(rng, ntests=40):
    # random tableaux with repeated nodes and duplicated stages, so that dim U < s happens
    okc = okr = 0
    chain_viol = 0
    dimdrop = 0
    for t in range(ntests):
        sizes = [1] + [rng.randint(1, 3) for _ in range(rng.randint(2, 4))]
        A, lev = random_tableau(sizes, rng, rng_int=1)
        s = len(lev)
        # duplicate a random stage (same row) to force dim U < s sometimes
        if t % 2 == 0:
            i = rng.choice([k for k in range(s) if lev[k] >= 1])
            A2 = sp.zeros(s + 1, s + 1)
            A2[:s, :s] = A
            # insert the copy as a new last stage with the same row as stage i
            A2[s, :s] = A[i, :]
            A = A2
            s += 1
        b = sp.Matrix([[R(rng.randint(-3, 3), rng.randint(1, 3)) for _ in range(s)]])
        U = col_closure(A, sp.diag(*(A * sp.ones(s, 1))), sp.ones(s, 1)).shape[1]
        dimdrop += U < s
        a, ch = test_33_case(A, None, b, rng, 'random %d' % t)
        okc += a
        chain_viol += not ch
        okr += test_33_rows(A, b, rng)
    print('Lemma 3.3: %d random tableaux (%d with dim U < s): column construction OK in %d, row construction OK in %d; '
          'chain levels of the new A violate n\'_j <= n_j in %d' % (ntests, dimdrop, okc, okr, chain_viol))
    # the hand-made example: levels 0,1,2,2 with c_3 = c_4 = 1, distinct rows
    A = sp.Matrix([[0, 0, 0, 0], [R(1, 2), 0, 0, 0], [0, 1, 0, 0], [R(1, 2), R(1, 2), 0, 0]])
    b = sp.Matrix([[R(1, 6), R(1, 3), R(1, 4), R(1, 4)]])
    found = False
    for trial in range(200):
        a, ch = test_33_case(A, None, b, rng, 'example (levels 0,1,2,2; c3 = c4 = 1)', verbose=False)
        if not ch:
            test_33_case(A, None, b, random.Random(trial + 1000), 'example', verbose=False)
            found = True
            break
    print('  hand-made 4-stage example: a random adapted eigenbasis gives longest-chain level sizes that exceed n_j: %s'
          % found)
    # explicit basis choice for the example: e1, e2, e3 + e4/2 (level 2), e3 (level 2)
    P = sp.Matrix([[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 1], [0, 0, R(1, 2), 0]])
    Am = P.inv() * A * P
    print('  explicit choice P = [e1, e2, e3 + e4/2, e3] (grading 0,1,2,2): A\' =', Am.tolist(),
          'longest-chain levels', levels(Am))


# ------------------------------------------------------------------ Lemma 3.6
def picard_value(word):
    """b w 1 for exact (Picard) values: Q_empty = 1, Q_{Cw} = t Q_w, Q_{Aw} = J Q_w; value int_0^1 Q."""
    t = sp.Symbol('t')
    Q = sp.Integer(1)
    for ch in reversed(word):
        Q = sp.expand(t * Q) if ch == 'C' else sp.integrate(Q, (t, 0, t))
    return sp.integrate(Q, (t, 0, 1))


def words_with(nA, nC):
    for pos in itertools.combinations(range(nA + nC), nA):
        yield ''.join('A' if k in pos else 'C' for k in range(nA + nC))


def test_36(pmax=11):
    cache = {}

    def val(w):
        if w not in cache:
            cache[w] = picard_value(w)
        return cache[w]
    worst = []
    for p in range(4, pmax + 1):
        for a in range(0, p):
            for j in range(0, p - a):
                e = p - 1 - a - j
                if e < 0:
                    continue
                best = 0
                for Du in range(0, e + 1):
                    Dw = e - Du
                    rows = [u for k in range(Du + 1) for u in words_with(a, k)]
                    cols = [w for k in range(Dw + 1) for w in words_with(j, k)]
                    M = sp.Matrix([[val(u + w) for w in cols] for u in rows])
                    r = M.rank()
                    assert r <= min(Du, Dw) + 1, (p, a, j, Du, Dw, r)
                    best = max(best, r)
                worst.append((p, a, j, e, best, e // 2 + 1))
                assert best <= e // 2 + 1
    attained = sum(1 for x in worst if x[4] == x[5])
    print('Lemma 3.6: p = 4..%d, all (a, j): every fully known block (rows: a letters A, <= Du letters C; columns: '
          'j letters A, <= Dw letters C; Du + Dw = e) has rank <= min(Du, Dw) + 1 <= floor(e/2) + 1; '
          'cases %d, bound attained in %d' % (pmax, len(worst), attained))
    # example e = 2: E[t_r t_s] formula
    ok = True
    for a in range(0, 4):
        for j in range(0, 4):
            m = a + j + 1
            for alpha in range(a + 1):
                for beta in range(j + 1):
                    u = 'A' * alpha + 'C' + 'A' * (a - alpha)
                    w = 'A' * beta + 'C' + 'A' * (j - beta)
                    # C of w multiplies coordinate r = j+1-beta, C of u multiplies s = m - alpha
                    r_, s_ = j + 1 - beta, m - alpha
                    if val(u + w) * sp.factorial(m) != R(r_ * (s_ + 1), (m + 1) * (m + 2)):
                        ok = False
    print('  e = 2 example: b u w 1 = r(s+1)/((m+1)(m+2)) / m! for all a, j <= 3 (rank-1 product form): %s' % ok)


if __name__ == '__main__':
    rng = random.Random(20261211)
    test_31(rng)
    test_32(rng)
    test_33(rng)
    test_36()
