"""Construction of realization/quadratic/lower/NOTES.md, written from the text only (build.py not read).
Works over Q (Fraction) or modulo a prime (class Fp).  Index conventions follow the text:
layers l = h-1,...,0; stage i = 1..n_l of layer l; nu is the list nu(t^0..t^{e+h})."""
import random
from fractions import Fraction

class Fp:
    __slots__ = ("v",)
    P = 2147483629          # prime, different from the author's 2^31-1 (tested in run_mod.py)
    def __init__(s, v): s.v = (v.v if isinstance(v, Fp) else v) % Fp.P
    def __add__(s, o): return Fp(s.v + Fp(o).v)
    __radd__ = __add__
    def __sub__(s, o): return Fp(s.v - Fp(o).v)
    def __rsub__(s, o): return Fp(Fp(o).v - s.v)
    def __mul__(s, o): return Fp(s.v * Fp(o).v)
    __rmul__ = __mul__
    def __neg__(s): return Fp(-s.v)
    def __truediv__(s, o):
        o = Fp(o); assert o.v != 0
        return Fp(s.v * pow(o.v, -1, Fp.P))
    def __eq__(s, o): return s.v == Fp(o).v
    def __hash__(s): return hash(s.v)
    def __bool__(s): return s.v != 0
    def __repr__(s): return str(s.v)

# polynomials = coefficient lists, lowest degree first
def pmul(a, b, F):
    r = [F(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b): r[i + j] = r[i + j] + x * y
    return r
def pJ(a, F): return [F(0)] + [x / F(i + 1) for i, x in enumerate(a)]
def pder(a, F): return [x * F(i) for i, x in enumerate(a)][1:]
def mono(d, F): return [F(0)] * d + [F(1)]
def ev(nu, a): 
    assert len(a) <= len(nu), "degree exceeds the domain of nu"
    s = a[0] * nu[0]
    for x, y in zip(a[1:], nu[1:]): s = s + x * y
    return s

def solve_inverse(V, F):
    """inverse of a square matrix, or None"""
    n = len(V); W = [list(r) + [F(int(i == j)) for j in range(n)] for i, r in enumerate(V)]
    for c in range(n):
        q = next((r for r in range(c, n) if W[r][c] != 0), None)
        if q is None: return None
        W[c], W[q] = W[q], W[c]
        iv = F(1) / W[c][c]; W[c] = [x * iv for x in W[c]]
        for r in range(n):
            if r != c and W[r][c] != 0:
                f = W[r][c]; W[r] = [x - f * y for x, y in zip(W[r], W[c])]
    return [r[n:] for r in W]

class System:
    def __init__(s, F):
        s.F = F; s.A = [[]]; s.c = [F(0)]; s.z = [F(1)]; s.B = [[F(1)]]; s.e = 0
    def comb(s, terms):
        """sum of coefficient*row, rows are lists of possibly different length (zero extended)"""
        n = len(s.c); r = [s.F(0)] * n
        for f, row in terms:
            if f != 0:
                for v, x in enumerate(row): r[v] = r[v] + f * x
        return r
    def add_stage(s, x, nu1, g, mp):
        """Lemma 1: nu1 = nu(1); g, mp rows with functionals nu(J f), -nu((t-x) f).  Returns r."""
        F = s.F; n = len(s.c); assert all(x != y for y in s.c), "node not new"
        g = list(g) + [F(0)] * (n - len(g)); mp = list(mp) + [F(0)] * (n - len(mp))
        m = [y / (cv - x) for y, cv in zip(mp, s.c)]
        row = g[:]
        for v, y in enumerate(m):
            if y != 0:
                for w, q in enumerate(s.A[v]): row[w] = row[w] + y * q
        zs = nu1
        for y, q in zip(m, s.z): zs = zs + y * q
        s.A.append(row); s.c.append(x); s.z.append(zs)
        return [-y for y in m] + [F(1)]
    def step(s, a, h, nu, nodes):
        """Lemmas 2 and 3. nodes(l) -> list of n_l nodes."""
        F = s.F; e = s.e; assert len(nu) == e + h + 1 and 1 <= a <= h
        R = {}; Pp = {}
        for l in range(h - 1, -1, -1):
            nl = h - l; xs = [None] + list(nodes(l)); assert len(xs) == nl + 1
            p = {nl: [F(1)]}
            for i in range(nl, 0, -1): p[i - 1] = pmul(p[i], [-xs[i], F(1)], F)
            def nuJ(poly, l=l):
                for _ in range(l): poly = pJ(poly, F)
                return ev(nu, poly)
            for i in range(1, nl + 1):
                if i == 1:
                    g = s.comb([(nuJ(pmul(p[1], pJ(mono(d, F), F), F)), s.B[d]) for d in range(e + 1)])
                    mp = s.comb([(-nuJ(pmul(p[0], mono(d, F), F)), s.B[d]) for d in range(e + 1)])
                else:
                    mp = [-y for y in R[l, i - 1]]
                    # p_i(t) J = sum_u J^{1+u} p_i^{(u)}(t)   (my formula for the q_u of the text)
                    terms = []; q = p[i]; u = 0
                    while q:
                        l2 = l + 1 + u; assert l2 <= h - 1
                        rem = q[:]
                        for i2 in range(i - 1, h - l2 + 1):      # p_{i2} has degree n_l2 - i2
                            pp = Pp[l2][i2]; dg = len(pp) - 1
                            if len(rem) - 1 == dg:
                                f = rem[-1]; terms.append((f, R[l2, i2]))
                                rem = [A_ - f * B_ for A_, B_ in zip(rem, pp)][:-1]
                        assert not rem
                        q = pder(q, F); u += 1
                    g = s.comb(terms)
                R[l, i] = s.add_stage(xs[i], nuJ(p[i]), g, mp)
            Pp[l] = p
        # functionals on P_{e+a}
        E = e + a; V = [[F(int(d == 0)) for d in range(E + 1)]]; rows = [[F(1)]]
        for l in range(h):
            for i in range(a, h - l + 1):
                fv = []
                for d in range(E + 1):
                    q = pmul(Pp[l][i], mono(d, F), F)
                    for _ in range(l): q = pJ(q, F)
                    fv.append(ev(nu, q))
                V.append(fv); rows.append(R[l, i])
        assert len(V) == E + 1, "this implementation uses the square case only"
        W = solve_inverse(V, F)                 # W V = I, so sum_i W[d][i] rows[i] has functional coeff of t^d
        if W is None: raise ArithmeticError("functionals dependent: nu not generic")
        s.B = [s.comb(list(zip(W[d], rows))) for d in range(E + 1)]; s.e = E
        assert all(y != 0 for y in s.z), "some z_s = 0: nu not generic"
    def normalized(s):
        """D A D^{-1}, D = diag(1/z): full n x n matrix"""
        n = len(s.c); F = s.F
        return [[s.A[i][j] * s.z[j] / s.z[i] if j < i else F(0) for j in range(n)] for i in range(n)]

def build(M, F, rnd_nu, node_source):
    s = System(F)
    for m in range(1, M + 1):
        e = m * (m - 1) // 2; assert s.e == e; h = 2 * m - 1
        nu = [rnd_nu(m, d) for d in range(e + h + 1)]
        s.step(m, h, nu, lambda l: [node_source(m, l, i) for i in range(1, h - l + 1)])
        assert s.e == m * (m + 1) // 2
    assert len(s.c) == 1 + M * (M + 1) * (4 * M - 1) // 6
    return s

def build_mod(M, seed=1):
    rg = random.Random(seed)
    return build(M, Fp, lambda m, d: Fp(rg.randrange(Fp.P)), lambda m, l, i: Fp(rg.randrange(1, Fp.P)))
