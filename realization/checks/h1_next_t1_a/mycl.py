"""mycl.py -- checker A of h1_next / h1_t1: own exact linear algebra for the closure model.

Written for this check, independently of xclos.py (check B), exact_levels.py, core.py and the h1_t1 / h1_next programs.
Only the input format is shared: a basis of W as rows of coefficients of t^1..t^D (JSON list of lists).

Model ([IP] = h1_lemmaIprime/NOTES.md Section 1): W1 = Q_1(W) = W + JW + tW.  A functional phi on W1 is stored as the
vector of its values on a fixed basis B of W1.  R phi = phi|W, S phi = phi(J.)|W, T phi = phi(t.)|W, as x-by-m matrices.
Stage functional at node c with history g: (T - cR) f = 0, S f = R g, (S + T - cR) g = 0.
S_0 = 0, S_(r+1) = S_r + {f : stage functional at some c in Q-bar with history g in S_r}.

Nodes: for a fixed level the unknowns are z = (f, y), g = y . basis(S_r); the conditions are M(c) z = 0, M(c) = M0 + c M1.
 - generic part: a basis of ker M(c) over the field Q(c) is computed symbolically (sympy DomainMatrix over QQ(c)),
   denominators are cleared, and the coefficient vectors of every power of c are taken (their span is the span of
   ker M(c0) over all c0 at which the basis stays a basis; at the finitely many other c0 the kernel is computed below).
   This differs from check B's xclos.py, which samples rational points.
 - special part: every c0 with rank M(c0) < r (r = rank over Q(c)) is a root of every r x r minor, so (Cauchy-Binet) of
   det(P M(c) Q) for every P, Q; D = gcd of three such determinants with random integer P, Q (each checked nonzero).
   For each irreducible factor F of D, ker M(theta) is computed over Q(theta) = Q[c]/F, and each kernel vector
   v = sum_j theta^j u_j contributes the rational vectors u_j (span of the kernels at all conjugates).
   To be safe the special part is also added at every root of D, including roots that are not special (harmless:
   the kernel there contains nothing outside the span of the generic coefficient vectors and special ones).
All of S_r is Galois-stable, so a rational basis is kept.
"""
import json, random, sys
from fractions import Fraction as Fr
import sympy as sp
from sympy.polys.matrices import DomainMatrix
from sympy import QQ

# ---------------------------------------------------------------- rational linear algebra (own)
def rref(rows, ncols):
    A = [list(map(Fr, r)) for r in rows]
    piv = []
    r = 0
    for c in range(ncols):
        p = next((i for i in range(r, len(A)) if A[i][c] != 0), None)
        if p is None:
            continue
        A[r], A[p] = A[p], A[r]
        inv = 1 / A[r][c]
        A[r] = [v * inv for v in A[r]]
        for i in range(len(A)):
            if i != r and A[i][c] != 0:
                f = A[i][c]
                A[i] = [a - f * b for a, b in zip(A[i], A[r])]
        piv.append(c)
        r += 1
        if r == len(A):
            break
    return A[:r], piv

def rank(rows, ncols):
    return len(rref(rows, ncols)[1]) if rows else 0

def nullspace(rows, ncols):
    if not rows:
        return [[Fr(int(i == j)) for i in range(ncols)] for j in range(ncols)]
    A, piv = rref(rows, ncols)
    out = []
    for j in range(ncols):
        if j in piv:
            continue
        v = [Fr(0)] * ncols
        v[j] = Fr(1)
        for i, pc in enumerate(piv):
            v[pc] = -A[i][j]
        out.append(v)
    return out

def span_basis(rows, ncols):
    return rref(rows, ncols)[0] if rows else []

def solve_coords(basis, v, ncols):
    """coordinates a with sum a_i basis_i = v (basis independent); None if v not in span."""
    n = len(basis)
    # columns = basis vectors
    M = [[basis[i][j] for i in range(n)] + [v[j]] for j in range(ncols)]
    A, piv = rref(M, n + 1)
    if n in piv:
        return None
    a = [Fr(0)] * n
    for i, pc in enumerate(piv):
        a[pc] = A[i][n]
    return a

# ---------------------------------------------------------------- polynomials (index = degree)
def Jp(p):
    return [Fr(0)] + [Fr(a) / (j + 1) for j, a in enumerate(p)]

def tp(p):
    return [Fr(0)] + [Fr(a) for a in p]

def pad(p, n):
    p = list(p) + [Fr(0)] * (n - len(p))
    return p[:n]

def rows_to_polys(rows):
    """rows: coefficients of t^1..t^D -> polynomials with index = degree."""
    return [[Fr(0)] + [Fr(a) for a in r] for r in rows]

# ---------------------------------------------------------------- the space
class Space:
    def __init__(self, Wpolys):
        self.W = [list(map(Fr, p)) for p in Wpolys]
        gens = self.W + [Jp(w) for w in self.W] + [tp(w) for w in self.W]
        N = max(len(g) for g in gens)
        self.N = N
        self.Wv = [pad(w, N) for w in self.W]
        assert rank(self.Wv, N) == len(self.W), 'W rows dependent'
        self.x = len(self.W)
        self.B = span_basis([pad(g, N) for g in gens], N)   # basis of W1 (rref)
        self.m = len(self.B)
        self.b = self.m - self.x
        co = lambda p: self.coords(p)
        self.Rm = [co(w) for w in self.W]
        self.Sm = [co(Jp(w)) for w in self.W]
        self.Tm = [co(tp(w)) for w in self.W]

    def coords(self, p):
        a = solve_coords(self.B, pad(p, self.N), self.N)
        assert a is not None, 'not in W1'
        return a

    def ev(self, phi, p):        # phi(p) for p in W1
        return sum(a * b for a, b in zip(self.coords(p), phi))

    def R(self, phi):
        return [sum(a * b for a, b in zip(r, phi)) for r in self.Rm]

    def S(self, phi):
        return [sum(a * b for a, b in zip(r, phi)) for r in self.Sm]

    def T(self, phi):
        return [sum(a * b for a, b in zip(r, phi)) for r in self.Tm]

    def has_monomial(self):
        for a in range(1, self.N):
            e = [Fr(0)] * self.N
            e[a] = Fr(1)
            if rank(self.Wv + [e], self.N) == self.x:
                return a
        return None

    # pencil M(c) = M0 + c M1 for the step with history basis Sb (list of m-vectors)
    def pencil(self, Sb):
        m, x, s = self.m, self.x, len(Sb)
        n = m + s
        RG = [[sum(self.Rm[i][k] * Sb[j][k] for k in range(m)) for j in range(s)] for i in range(x)]
        SG = [[sum(self.Sm[i][k] * Sb[j][k] for k in range(m)) for j in range(s)] for i in range(x)]
        TG = [[sum(self.Tm[i][k] * Sb[j][k] for k in range(m)) for j in range(s)] for i in range(x)]
        M0, M1 = [], []
        for i in range(x):   # (T - cR) f = 0
            M0.append(list(self.Tm[i]) + [Fr(0)] * s)
            M1.append([-v for v in self.Rm[i]] + [Fr(0)] * s)
        for i in range(x):   # S f - R g = 0
            M0.append(list(self.Sm[i]) + [-v for v in RG[i]])
            M1.append([Fr(0)] * n)
        for i in range(x):   # (S + T - cR) g = 0
            M0.append([Fr(0)] * m + [a + b for a, b in zip(SG[i], TG[i])])
            M1.append([Fr(0)] * m + [-v for v in RG[i]])
        return M0, M1, n

C = sp.Symbol('c')

def sym_pencil(M0, M1):
    return sp.Matrix([[sp.Rational(a.numerator, a.denominator) + C * sp.Rational(b.numerator, b.denominator)
                       for a, b in zip(r0, r1)] for r0, r1 in zip(M0, M1)])

def generic_kernel_coeffs(M0, M1, n):
    """rank over Q(c), and rational coefficient vectors of a polynomial basis of ker M(c) over Q(c)."""
    Ms = sym_pencil(M0, M1)
    K = QQ.frac_field(C)
    dM = DomainMatrix.from_Matrix(Ms).convert_to(K)
    r = dM.rank()
    ns = dM.nullspace().to_Matrix()           # rows = basis vectors of the kernel
    out = []
    for i in range(ns.rows):
        v = [sp.together(ns[i, j]) for j in range(n)]
        den = sp.lcm([sp.fraction(e)[1] for e in v])
        v = [sp.Poly(sp.cancel(e * den), C) for e in v]
        deg = max((p.degree() for p in v if not p.is_zero), default=0)
        for k in range(deg + 1):
            out.append([Fr(int(sp.fraction(p.coeff_monomial(C ** k))[0]), int(sp.fraction(p.coeff_monomial(C ** k))[1]))
                        for p in v])
    return r, out

def det_poly(M0, M1, P, Q):
    A0 = [[sum(P[i][k] * sum(M0[k][l] * Q[l][j] for l in range(len(Q))) for k in range(len(P[0])))
           for j in range(len(Q[0]))] for i in range(len(P))]
    A1 = [[sum(P[i][k] * sum(M1[k][l] * Q[l][j] for l in range(len(Q))) for k in range(len(P[0])))
           for j in range(len(Q[0]))] for i in range(len(P))]
    Ms = sym_pencil(A0, A1)
    d = DomainMatrix.from_Matrix(Ms).convert_to(QQ[C]).det()
    return sp.Poly(QQ[C].to_sympy(d), C)

def special_poly(M0, M1, r, n, rng):
    rows = len(M0)
    if r == 0:
        return sp.Poly(1, C)
    g = None
    got = 0
    tries = 0
    while got < 3:
        tries += 1
        assert tries < 30, 'determinants vanish identically too often'
        P = [[Fr(rng.randint(-50, 50)) for _ in range(rows)] for _ in range(r)]
        Q = [[Fr(rng.randint(-50, 50)) for _ in range(r)] for _ in range(n)]
        d = det_poly(M0, M1, P, Q)
        if d.is_zero:
            continue
        g = d if g is None else sp.gcd(g, d)
        got += 1
    return g

def toFr(q):
    try:
        return Fr(int(q.numerator), int(q.denominator))
    except AttributeError:
        a, b = sp.fraction(sp.nsimplify(q))
        return Fr(int(a), int(b))

def special_kernel_coeffs(M0, M1, n, F):
    """F irreducible over Q: rational coefficient vectors of ker M(theta), theta a root of F."""
    deg = F.degree()
    if deg == 1:
        c0 = -F.coeff_monomial(1) / F.coeff_monomial(C)
        c0 = Fr(int(sp.fraction(c0)[0]), int(sp.fraction(c0)[1]))
        rows = [[a + c0 * b for a, b in zip(r0, r1)] for r0, r1 in zip(M0, M1)]
        return nullspace(rows, n), [c0]
    th = sp.CRootOf(F.as_expr(), 0)
    K = QQ.algebraic_field(th)
    Ms = sym_pencil(M0, M1).subs(C, th)
    dM = DomainMatrix.from_Matrix(Ms).convert_to(K)
    ns = dM.nullspace()
    out = []
    for row in ns.to_list():
        # each entry is an element of K; take its coefficients in the power basis of the primitive element
        reps = [list(reversed(e.to_list())) for e in row]
        L = max(len(rp) for rp in reps)
        # multiply by powers of the generator to get the whole K-span (coefficient vectors)
        for j in range(L):
            out.append([toFr(rp[j]) if j < len(rp) else Fr(0) for rp in reps])
        # K-multiples: generator powers (the span of coefficient vectors of theta^k v for k < deg)
        for k in range(1, deg):
            prod = [K.mul(e, K.from_sympy(th ** k)) for e in row]
            reps2 = [list(reversed(e.to_list())) for e in prod]
            for j in range(max(len(rp) for rp in reps2)):
                out.append([toFr(rp[j]) if j < len(rp) else Fr(0) for rp in reps2])
    return out, [th]

def step(sp_, Sb, rng, info=None):
    M0, M1, n = sp_.pencil(Sb)
    m = sp_.m
    r, gen = generic_kernel_coeffs(M0, M1, n)
    D = special_poly(M0, M1, r, n, rng)
    new = [v[:m] for v in gen]
    nodes = []
    for F, mult in sp.factor_list(D.as_expr(), C)[1]:
        F = sp.Poly(F, C)
        if F.degree() < 1:
            continue
        vecs, roots = special_kernel_coeffs(M0, M1, n, F)
        nodes.append((F.as_expr(), len(vecs)))
        new += [v[:m] for v in vecs]
    if info is not None:
        info.append(dict(rank=r, special=str(D.as_expr()), factors=nodes))
    return span_basis(list(Sb) + new, m)

def closure(sp_, rng, maxlev=30, verbose=False):
    Sb = []
    levels = []
    infos = []
    for _ in range(maxlev):
        info = []
        Sn = step(sp_, Sb, rng, info)
        infos.append(info[0])
        if len(Sn) == len(Sb):
            break
        Sb = Sn
        levels.append(len(Sb))
        if verbose:
            print('  level', len(levels), 'dim', len(Sb), 'rank on W', rank([sp_.R(f) for f in Sb], sp_.x),
                  'special poly', info[0]['special'], flush=True)
        if len(Sb) == sp_.m:
            break
    return levels, Sb, infos

def load_rows(path):
    with open(path) as fh:
        txt = fh.read().strip()
    return json.loads(txt)

if __name__ == '__main__':
    rng = random.Random(7)
    for path in sys.argv[1:]:
        rows = load_rows(path)
        sp_ = Space(rows_to_polys(rows))
        print(path, 'x', sp_.x, 'm', sp_.m, 'b', sp_.b, 'monomial', sp_.has_monomial(), flush=True)
        lev, Sb, infos = closure(sp_, rng, verbose=True)
        print('  levels', lev, 'closure', len(Sb), 'of', sp_.m, 'killable', len(Sb) == sp_.m, flush=True)
