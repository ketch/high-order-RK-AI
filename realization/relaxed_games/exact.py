"""Exact (characteristic 0) construction and check of the special-node plays (NOTES2.md, Section A1).

usage: python3 exact.py pattern.json index seed out.json
The pattern (order H, lowest level cut L, special?) is read from a play saved over F_q (sample.py *_best.json). It must be the
d_7 = 10 / d_8 = 13 pattern: special stages s1, s2 = s1 + 2 at levels H1, H1 + 1, with the two stages before s1 cutting level
H1 - 1 (the second of them with U_(L-1) = 0 and u_(L) = 1 for its lowest level L), and stages s1, s1 + 1 cutting level H1.
Construction:
  * all other stages: random small integer nodes, functionals = random integer combinations of a basis of the functionals that
    kill W_x(H) + U_(L-1); accepted only if they cut exactly [L, H];
  * stage s1 (rational): node y and an element h of T_y(U_(H1-1)) chosen after stage s1 - 3; the functional of stage s1 - 2
    is generic and h is restricted to its kernel conditions; the node of stage s1 - 1 is the unique root of a determinant that
    is linear in it, so that its functional kills h and D_y h = h + (t - y) h';
  * stage s2: its node z and the node x of stage s1 + 1 solve two polynomial equations (two 3x3 minors of the level-(H1+1)
    pencil); R(x) = resultant, an irreducible factor f of R gives the number field K = Q(alpha), and z is the root in K of the
    gcd of all minors.
Then every move is checked again in exact arithmetic over K by replay(): distinct nodes, nu kills W_x(H), nu does not kill
U_H, the levels cut are exactly [L, H], closure U_(j-1) + tU_(j-1) + JU_(j-1) in U_j, U_k = 0, the d-sequence; and the two
special stages have slack >= 1 at their level while the generic slack (at a random rational node) is 0.
"""
import sys
import json
import random
from sympy import QQ, Poly, symbols, resultant, factor_list, CRootOf, Matrix, gcd as sgcd, Rational
from sympy.polys.matrices import DomainMatrix
from sympy.polys.domains import AlgebraicField


class XS:
    """exact U-game state over a field K (sympy domain)."""
    def __init__(self, k, K):
        self.k, self.K = k, K
        self.U = [[[K.one if i == l else K.zero for i in range(k + 1)] for l in range(j + 1)] for j in range(k + 1)]
        self.inv = [K.zero] + [K.convert(QQ(1, i)) for i in range(1, k + 2)]
        self.used, self.orders, self.moves = [], [], []

    def copy(self):
        s = XS.__new__(XS)
        s.k, s.K, s.inv = self.k, self.K, self.inv
        s.U = [[list(r) for r in B] for B in self.U]
        s.used, s.orders, s.moves = list(self.used), list(self.orders), list(self.moves)
        return s

    def dm(self, rows, n=None):
        n = self.k + 1 if n is None else n
        return DomainMatrix([list(r) for r in rows], (len(rows), n), self.K)

    def rank(self, rows):
        return 0 if not rows else self.dm(rows, len(rows[0])).rank()

    def J(self, v):
        assert v[self.k] == self.K.zero
        return [self.K.zero] + [v[i] * self.inv[i + 1] for i in range(self.k)]

    def tm(self, v, x):
        assert v[self.k] == self.K.zero
        return [(v[i - 1] if i else self.K.zero) - x * v[i] for i in range(self.k + 1)]

    def Dl(self, h, y):        # h + (t - y) h'
        K, k = self.K, self.k
        d = [h[i + 1] * K.convert(QQ(i + 1)) for i in range(k)] + [K.zero]
        return [a + b for a, b in zip(h, self.tm(d, y))]

    def W(self, H, x):
        return [self.J(u) for u in self.U[H - 1]] + [self.tm(u, x) for u in self.U[H - 1]] if H >= 1 else []

    def ann(self, rows, H):
        """basis of functionals on P_H (padded) killing all rows."""
        k, K = self.k, self.K
        if not rows:
            return [[K.one if i == l else K.zero for i in range(k + 1)] for l in range(H + 1)]
        N = self.dm([r[:H + 1] for r in rows], H + 1).nullspace()
        out = []
        for i in range(N.shape[0]):
            v = [N[i, j].element for j in range(H + 1)] + [K.zero] * (k - H)
            out.append(v)
        return out

    def dot(self, a, b):
        s = self.K.zero
        for x, y in zip(a, b):
            s += x * y
        return s

    def cut(self, B, nu):
        vals = [self.dot(r, nu) for r in B]
        idx = next((i for i, v in enumerate(vals) if v != self.K.zero), None)
        if idx is None:
            return B
        out = []
        for a, r in enumerate(B):
            if a != idx:
                f = vals[a] / vals[idx]
                out.append([ra - f * ri for ra, ri in zip(r, B[idx])])
        return out

    def slack(self, j, x):
        return len(self.U[j]) - self.rank(self.W(j, x))

    def apply(self, x, H, nu, check=True):
        K = self.K
        assert x not in self.used, 'repeated node'
        assert all(c == K.zero for c in nu[H + 1:])
        Wr = self.W(H, x)
        assert all(self.dot(w, nu) == K.zero for w in Wr), 'nu does not kill W_x(H)'
        assert any(self.dot(r, nu) != K.zero for r in self.U[H]), 'nu does not cut U_H'
        L = None
        for j in range(H + 1):
            nb = self.cut(self.U[j], nu)
            if len(nb) < len(self.U[j]):
                L = j if L is None else L
            else:
                assert L is None, 'levels cut do not form an interval'
            self.U[j] = nb
        self.used.append(x); self.orders.append(H); self.moves.append((x, H, nu))
        if check:
            self.check_closure()
        return L

    def check_closure(self):
        for j in range(1, self.k + 1):
            if not self.U[j - 1]:
                continue
            r0 = self.rank(self.U[j])
            assert r0 == len(self.U[j])
            ext = self.U[j] + self.U[j - 1] + self.W(j, self.K.zero)
            assert self.rank(ext) == r0, 'closure violated'

    def coords(self, B, w):
        """coordinates of w in the basis B (rows); asserts membership."""
        n = len(B)
        M = self.dm([list(col) for col in zip(*(B + [w]))], n + 1)    # columns = basis vectors and w
        N = M.nullspace()
        assert N.shape[0] >= 1
        row = [N[0, j].element for j in range(n + 1)]
        assert row[n] != self.K.zero, 'not in span'
        return [-c / row[n] for c in row[:n]]

    def T(self, j, y):
        """basis of T_y(U_j) = {h in U_j : h(0) = 0, h + (t-y)h' in U_j}."""
        B = self.U[j]
        if not B:
            return []
        Phi = self.ann(B, j)                                   # functionals on P_j killing U_j
        img = [self.Dl(b, y) for b in B]
        rows = [[b[0] for b in B]] + [[self.dot(ph, im) for im in img] for ph in Phi]   # conditions on coefficients c
        N = self.dm(rows, len(B)).nullspace()
        out = []
        for i in range(N.shape[0]):
            c = [N[i, a].element for a in range(len(B))]
            out.append([sum((c[a] * B[a][m] for a in range(len(B))), self.K.zero) for m in range(self.k + 1)])
        return out

    def d(self):
        return [sum(1 for o in self.orders if o < j) for j in range(self.k + 1)]


def generic_move(S, H, L, rnd, node=None, extra=()):
    """random integer node (or the given one) and random integer combination of the functionals killing W_x(H) + U_(L-1)
    (+ extra rows); returns the new state, or None."""
    K = S.K
    for _ in range(50):
        x = node if node is not None else K.convert(QQ(rnd.choice([-1, 1]) * rnd.randint(1, 60), rnd.randint(1, 7)))
        if x == K.zero or x in S.used:
            continue
        rows = S.W(H, x) + (S.U[L - 1] if L >= 1 else []) + list(extra)
        A = S.ann(rows, H)
        if not A:
            if node is not None:
                return None
            continue
        for _ in range(10):
            co = [K.convert(QQ(rnd.randint(-5, 5))) for _ in A]
            nu = [sum((c * a[i] for c, a in zip(co, A)), K.zero) for i in range(S.k + 1)]
            if any(S.dot(r, nu) != K.zero for r in S.U[L]):
                T = S.copy()
                if T.apply(x, H, nu) == L:
                    return T
        if node is not None:
            return None
    return None


def stage_unknown_node(S, H, L, need):
    """node x (unknown) of a stage of order H cutting from L, whose functional also kills the vectors in `need`; the condition
    is det = 0, linear in x here (U_(H-1) of dim 1 and U_(L-1) = 0 are asserted). Returns (x, state) or None."""
    K, k = S.K, S.k
    assert len(S.U[H - 1]) == 1 and (L == 0 or not S.U[L - 1])
    X = symbols('X')
    B = S.U[H]
    u = S.U[H - 1][0]
    vecs_c = [S.coords(B, S.J(u)), S.coords(B, S.tm(u, K.zero))]
    cu = S.coords(B, u)
    vecs_c += [S.coords(B, w) for w in need]
    assert len(vecs_c) == len(B), 'determinant not square'
    tos = lambda c: K.to_sympy(c)
    M = Matrix([[tos(c) for c in vecs_c[0]], [tos(a) - X * tos(b) for a, b in zip(vecs_c[1], cu)]] + [[tos(c) for c in v] for v in vecs_c[2:]])
    p = Poly(M.det(), X)
    assert p.degree() == 1, 'determinant not linear in the node'
    xr = -p.all_coeffs()[1] / p.all_coeffs()[0]
    x = K.from_sympy(xr)
    rows = S.W(H, x) + list(need)
    A = S.ann(rows, H)
    for nu in A:
        if any(S.dot(r, nu) != K.zero for r in S.U[L]):
            T = S.copy()
            if T.apply(x, H, nu) == L:
                return x, T
    return None


def run(pattern, k, seed):
    rnd = random.Random(seed)
    sp = [i for i, (H, L, s) in enumerate(pattern) if s]
    assert len(sp) == 2 and sp[1] == sp[0] + 2
    s1, s2 = sp
    H1 = pattern[s1][0]
    assert pattern[s2][0] == H1 + 1 and pattern[s1 - 1][:2] == pattern[s1 - 2][:2]
    Hm, Lm = pattern[s1 - 1][:2]
    assert Lm <= H1 - 1 <= Hm
    S = XS(k, QQ)
    nu = [QQ(1)] + [QQ(0)] * k
    S.apply(QQ(0), k, nu)
    for i in range(1, s1 - 2):
        H, L, _ = pattern[i]
        S = generic_move(S, H, L, rnd)
        assert S is not None, 'generic stage %d failed' % (i + 1)
    # stage s1 design: node y, element h of T_y(U_(H1-1))
    y = QQ(rnd.randint(61, 200), rnd.randint(1, 5))
    F = S.T(H1 - 1, y)
    H, L, _ = pattern[s1 - 2]
    S = generic_move(S, H, L, rnd)                      # stage s1 - 2, generic
    nu8 = S.moves[-1][2]
    rows = [[S.dot(nu8, f) for f in F], [S.dot(nu8, S.Dl(f, y)) for f in F]]
    Nn = S.dm(rows, len(F)).nullspace()
    assert Nn.shape[0] >= 2, 'family too small after stage s1-2'
    c1 = [Nn[0, a].element for a in range(len(F))]; c2 = [Nn[1, a].element for a in range(len(F))]
    p = QQ(rnd.randint(1, 9), rnd.randint(1, 9))
    h = [sum((((c1[a] + p * c2[a]) * F[a][m]) for a in range(len(F))), QQ(0)) for m in range(k + 1)]
    r = stage_unknown_node(S, Hm, Lm, [h, S.Dl(h, y)])
    assert r is not None, 'stage s1-1 failed'
    x9, S = r
    sl = S.slack(H1, y)
    gen = S.slack(H1, QQ(7919, 13))
    assert sl >= 1 and gen == 0, ('stage s1 is not special', sl, gen)
    H, L, _ = pattern[s1]
    S = generic_move(S, H, L, rnd, node=y)
    assert S is not None, 'stage s1 failed'
    # stages s1+1 (node x) and s2 (node z): resultant
    X, Z = symbols('X Z')
    H, L, _ = pattern[s1 + 1]
    assert H == H1 and L == H1 - 1 and not S.U[L - 1]
    B6 = S.U[H1]; U5 = S.U[H1 - 1]
    tos = lambda c: S.K.to_sympy(c)
    Wc = [S.coords(B6, S.J(u)) for u in U5] + [None] * 0
    rowsx = [[tos(c) for c in w] for w in Wc] + [[tos(a) - X * tos(b) for a, b in zip(S.coords(B6, S.tm(u, QQ(0))), S.coords(B6, u))] for u in U5]
    Mx = Matrix(rowsx)
    ns = Mx.nullspace()
    assert len(ns) == 1, 'functional of stage s1+1 not unique on U_H1'
    n = ns[0]
    from sympy import lcm, fraction, together
    den = 1
    for e in n:
        den = lcm(den, fraction(together(e))[1])
    n = [Poly(together(e * den), X) for e in n]
    pidx = max(range(len(n)), key=lambda i: n[i].degree() if not n[i].is_zero else -1)
    Bp = []
    for i in range(len(n)):
        if i == pidx:
            continue
        cvec = [Poly(0, X)] * len(n)
        cvec[i] = n[pidx]; cvec[pidx] = -n[i]
        Bp.append([sum((cvec[a] * Poly(tos(B6[a][m]), X) for a in range(len(n))), Poly(0, X)) for m in range(k + 1)])
    Phi = S.ann(B6, H1)                                      # functionals killing U_H1 (before stage s1+1)
    piv = None
    Bm = Matrix([[tos(c) for c in b] for b in B6])
    for cols in __import__('itertools').combinations(range(k + 1), len(B6)):
        if Bm[:, list(cols)].det() != 0:
            piv = list(cols); break
    Binv = Bm[:, piv].inv()

    def Dl_sym(hp):        # hp: list of Polys in X (coefficients of a polynomial in t); returns h + (t - Z) h' as sympy exprs
        hh = [e.as_expr() for e in hp]
        d = [hh[i + 1] * (i + 1) for i in range(k)] + [0]
        return [hh[i] + (d[i - 1] if i else 0) - Z * d[i] for i in range(k + 1)]
    rowsM = []
    imgs = [Dl_sym(b) for b in Bp]
    for ph in Phi:
        rowsM.append([sum(tos(ph[m]) * im[m] for m in range(k + 1)) for im in imgs])
    rowsM.append([sum(Matrix([[im[c] for c in piv]]) * Binv * Matrix([e.as_expr() for e in n])) for im in imgs])
    M = Matrix(rowsM)
    assert M.shape == (3, 4), M.shape
    minors = [Poly(M[:, [c for c in range(4) if c != drop]].det(), X, Z) for drop in range(4)]
    G = minors[0]
    for mnr in minors[1:]:
        G = G.gcd(mnr)
    print('gcd of the four minors: total degree', G.total_degree(), ' factors:',
          [(str(f), e) for f, e in factor_list(G.as_expr())[1]], flush=True)
    for f, e in factor_list(G.as_expr())[1]:
        fp = Poly(f, X, Z)
        if fp.degree(Z) == 1 and fp.degree(X) >= 1 and fp.as_expr() != X - Z:   # a curve of solutions, rational in X (z = 0 and z = x are excluded: nodes must be distinct and nonzero)
            c1 = fp.as_expr().coeff(Z, 1); c0 = fp.as_expr().subs(Z, 0)
            # stage s2 must cut exactly [H1, H1+1]: U_(H1-1) (dim 1 after stage s1+1) must lie in W_z(H1+1).
            # Condition on the curve: the 7x7 determinants [6 of the 8 rows of W_z; f] vanish (rows scaled by c1 to be polynomial).
            import itertools as _it
            P0 = Poly(0, X)
            e = [sum((n[a] * Poly(tos(cc), X) for a, cc in enumerate(S.coords(B6, w))), P0) for w in U5]
            assert len(U5) == 2
            fv = [e[1] * Poly(tos(U5[0][m]), X) - e[0] * Poly(tos(U5[1][m]), X) for m in range(k + 1)]
            c1p, c0p = Poly(c1, X), Poly(c0, X)
            Jrows = [[P0] + [b[i] * Poly(Rational(1, i + 1), X) for i in range(k)] for b in Bp]
            Trows = [[(c1p * (b[i - 1] if i else P0)) + c0p * b[i] for i in range(k + 1)] for b in Bp]
            rows8 = Jrows + Trows
            ncol = len([m for m in range(1, k + 1)])
            g = None
            for sub in _it.combinations(range(len(rows8)), ncol - 1):
                Mg = Matrix([[r[m].as_expr() for m in range(1, k + 1)] for r in [rows8[i] for i in sub] + [fv]])
                dd = Poly(Mg.det(), X)
                if not dd.is_zero:
                    g = dd if g is None else g.gcd(dd)
                    if g.degree() <= 0:
                        break
            print('  L-condition on the curve: gcd of determinants has degree', None if g is None else g.degree(),
                  ' factor degrees', None if g is None else [(Poly(ff, X).degree(), ee) for ff, ee in factor_list(g.as_expr())[1]], flush=True)
            if g is not None and g.degree() >= 1:
                for ff, ee in sorted(factor_list(g.as_expr())[1], key=lambda t: Poly(t[0], X).degree()):
                    fq = Poly(ff, X)
                    if fq.degree() < 1:
                        continue
                    if fq.degree() == 1:
                        Kf = QQ; al = QQ.from_sympy(-fq.all_coeffs()[1] / fq.all_coeffs()[0])
                    else:
                        Kf = AlgebraicField(QQ, CRootOf(fq.as_expr(), 0)); al = Kf.from_sympy(Kf.ext)
                    ev = lambda pp: sum((Kf.convert(QQ.from_sympy(c)) * al ** i for i, c in enumerate(reversed(Poly(pp, X).all_coeffs()))), Kf.zero)
                    if ev(c1) == Kf.zero:
                        continue
                    zz = -ev(c0) / ev(c1)
                    try:
                        T = rebuild(S, Kf, pattern, s1, al, zz, rnd, k)
                    except AssertionError as err:
                        print('  factor of degree %d: failed: %s' % (fq.degree(), str(err)[:300]), flush=True)
                        continue
                    print('  factor of degree %d works' % fq.degree(), flush=True)
                    return T, fq
            for trial in range(2):
                xr = Rational(rnd.choice([-1, 1]) * rnd.randint(1, 300), rnd.randint(1, 9))
                if c1.subs(X, xr) == 0:
                    continue
                zr = -c0.subs(X, xr) / c1.subs(X, xr)
                try:
                    T = rebuild(S, QQ, pattern, s1, QQ(xr.p, xr.q), QQ(zr.p, zr.q), rnd, k)
                except AssertionError as err:
                    print('  curve factor of bidegree (%d,1), x = %s, z = %s: failed: %s' % (fp.degree(X), xr, zr, err), flush=True)
                    continue
                print('  curve factor of bidegree (%d,1): x = %s, z = %s works' % (fp.degree(X), xr, zr), flush=True)
                return T, Poly(X - xr, X)
    minors = [m.exquo(G) for m in minors]
    R = Poly(resultant(minors[0].as_expr(), minors[1].as_expr(), Z), X)
    facs = sorted(factor_list(R.as_expr(), X)[1], key=lambda t: Poly(t[0], X).degree())
    print('resultant degree', R.degree(), ' factor degrees', [Poly(f, X).degree() for f, e in facs], flush=True)
    for f, e in facs:
        fp = Poly(f, X)
        if fp.degree() < 1:
            continue
        if fp.degree() == 1:
            K = QQ
            alpha = K.from_sympy(-fp.all_coeffs()[1] / fp.all_coeffs()[0])
        else:
            K = AlgebraicField(QQ, CRootOf(fp.as_expr(), 0))
            alpha = K.from_sympy(K.ext)
        # z: gcd of the minors at x = alpha, over K
        polys = []
        for mnr in minors:
            cz = Poly(mnr.as_expr(), Z, X)
            coeffs = []
            for dz in range(cz.degree(Z), -1, -1):
                cx = Poly(cz.as_expr().coeff(Z, dz) if dz else cz.as_expr().subs(Z, 0), X)
                val = K.zero
                for c in cx.all_coeffs():
                    val = val * alpha + K.convert(QQ(c))
                coeffs.append(val)
            polys.append(Poly.from_list(coeffs, Z, domain=K))
        g = polys[0]
        for pz in polys[1:]:
            g = g.gcd(pz)
        if g.degree() != 1:
            print('  factor of degree', fp.degree(), ': gcd of the minors has degree', g.degree(), '-> skipped', flush=True)
            continue
        gc = g.rep.to_list()
        z = -gc[1] / gc[0]
        print('  factor of degree', fp.degree(), ': z found; building the play over K', flush=True)
        try:
            T = rebuild(S, K, pattern, s1, alpha, z, rnd, k)
        except AssertionError as err:
            print('  failed:', err, flush=True)
            continue
        return T, fp
    raise AssertionError('no factor works')


def rebuild(S, K, pattern, s1, alpha, z, rnd, k):
    """move the state to K and finish the play from stage s1+1."""
    T = XS(k, K)
    for (x, H, nu) in S.moves:
        T.apply(K.convert(x), H, [K.convert(c) for c in nu], check=False)
    T.check_closure()
    H, L, _ = pattern[s1 + 1]
    T2 = generic_move(T, H, L, rnd, node=alpha)
    assert T2 is not None, 'stage s1+1 with node alpha failed'
    H2 = pattern[s1 + 2][0]
    sl, gen = T2.slack(H2, z), T2.slack(H2, K.convert(QQ(7919, 13)))
    assert sl >= 1 and gen == 0, ('stage s2 not special', sl, gen)
    T = None
    for L2 in [pattern[s1 + 2][1]] + [l for l in range(H2, -1, -1) if l != pattern[s1 + 2][1]]:
        T = generic_move(T2, H2, L2, rnd, node=z)
        if T is not None:
            break
    assert T is not None, 'no move at the special node z'
    gx = T.K.convert(QQ(7919, 13))
    info = 'after stage s2: L = %s, u = %s, slack at a generic node by level = %s' % (
        T.moves and L2, [len(b) for b in T.U], [T.slack(j, gx) if T.U[j] else None for j in range(k + 1)])
    # remaining stages: those of order < k as in the pattern (any lowest level), then finish with stages of order k (cost 0)
    for i in range(s1 + 3, len(pattern)):
        H, L, _ = pattern[i]
        if H >= k:
            T1 = generic_move(T, H, L, rnd)
            if T1 is not None:
                T = T1
            continue
        T1 = None
        for L1 in [L] + [l for l in range(H, -1, -1) if l != L]:
            T1 = generic_move(T, H, L1, rnd)
            if T1 is not None:
                break
        assert T1 is not None, 'stage %d (order %d) failed; ' % (i + 1, H) + info
        T = T1
    for _ in range(4 * (k + 1)):
        if not T.U[k]:
            break
        T1 = None
        for L1 in range(0, k + 1):
            if T.U[L1]:
                T1 = generic_move(T, k, L1, rnd)
                if T1 is not None:
                    break
        assert T1 is not None, 'cannot finish with stages of order k; ' + info + '; now u = %s' % [len(b) for b in T.U]
        T = T1
    assert not T.U[k]
    return T


def replay(k, K, moves):
    """independent exact check of a play (list of (node, order, functional)) over K."""
    S = XS(k, K)
    info = []
    for (x, H, nu) in moves:
        sl = S.slack(H, x) if H >= 1 else None
        gen = S.slack(H, K.convert(QQ(104729, 31))) if H >= 1 else None
        L = S.apply(x, H, nu)
        info.append((H, L, sl, gen))
    assert all(len(b) == 0 for b in S.U)
    return S.d(), info


if __name__ == '__main__':
    fn, idx, seed, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    Zs = json.load(open(fn))
    k, q0 = Zs['k'], Zs['q']
    sys.path.insert(0, '.')
    import numpy as np
    from engine import State
    play = Zs['plays'][idx]
    S0 = State(k, q0)
    pattern = []
    for x, H, nu in play:
        D = S0.D()
        L = S0.apply(x, H, np.array(nu, np.int64))
        pattern.append((H, L, bool(H >= 1 and x != 0 and D[H, x] < D[H, 1:].max())))
    print('pattern', pattern, ' target d', S0.d(), flush=True)
    T, fp = run(pattern, k, seed)
    d, info = replay(k, T.K, T.moves)
    print('exact replay over', T.K, ': d =', d, flush=True)
    for i, (H, L, sl, gen) in enumerate(info):
        print('  stage %2d: order %d, cut [%s,%d], slack at the node %s, generic slack %s' % (i + 1, H, L, H, sl, gen))
    assert d == S0.d()
    json.dump({'k': k, 'field_minpoly': str(fp.as_expr()), 'pattern': pattern, 'd': d,
               'moves': [[str(T.K.to_sympy(x)), H, [str(T.K.to_sympy(c)) for c in nu]] for x, H, nu in T.moves]}, open(out, 'w'))
    print('written', out)
