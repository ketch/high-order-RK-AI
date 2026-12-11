"""Check B of realization/h1_lemmaIprime/NOTES.md: own exact closure over Q-bar, with all nodes.

Written independently of ../../h1_lemmaIprime/*.py, ../h1_b/*.py and ../growth14_a/*.py (only the
input format of the example files is shared: rows = coefficients of t^1..t^(k+1) of a basis of W).

Model (h1/NOTES.md Section 4): W1 = Q_1(W) = W + JW + tW, functionals phi on W1 (coordinates in the dual
basis of an RREF basis of W1).  R phi = phi|W, S phi = phi(J.)|W, T phi = phi(t.)|W.
S_0 = 0, S_(r+1) = S_r + span{ f : f in E_c, S f = R g, g in S_r cap G_c, for some c in Q-bar },
E_c = ker(T - cR), G_c = ker(S + T - cR).

Each S_r is invariant under Gal(Q-bar/Q), hence spanned by rational vectors; we compute a rational basis.
One step: unknowns z = (phi, y) (g = y . basis(S_r)); M(c) z = 0 with M(c) = M0 - c M1 (3x rows):
    (T - cR) phi = 0,   S phi - R g = 0,   (S + T - cR) g = 0.
The new functionals are the phi-parts of ker M(c) over all c in Q-bar.
  * generic part: r = generic rank; the kernel at 2r + 2 distinct rational points that are not roots of D
    (below) spans the generic part: a fixed nonzero r x r minor m(c) has degree <= r, the Cramer kernel
    vectors built on it have degree <= r and span ker M(c) where m(c) != 0, so r + 1 points with m != 0
    (guaranteed among 2r + 1 points) give all their coefficient vectors (Vandermonde).
  * special part: c with rank M(c) < r are roots of every r x r minor, hence (Cauchy-Binet) of
    det(P M(c) Q) for any P (r x rows), Q (cols x r).  D = gcd of two such determinants (each nonzero).
    For each irreducible factor F of D (degree d) we compute ker M(theta) over Q(theta) = Q[c]/(F) and
    take, for each kernel vector v = sum_j theta^j u_j, the rational vectors u_j: their Q-bar span is the
    sum of ker M(theta') over the d conjugates theta' (Vandermonde).  Roots of D that are not special
    contribute a subspace of the generic part, which is harmless.
So the computed S_(r+1) is exact (no probabilistic step: a random P, Q with det == 0 is detected and redrawn).
"""
import sys, random, json
from fractions import Fraction as Fr
import sympy as sp

# ------------------------------------------------------------------ linear algebra over Q
def rref(M):
    A = [[Fr(v) for v in row] for row in M]
    piv = []; r = 0
    if not A: return A, piv
    nc = len(A[0])
    for c in range(nc):
        i = r
        while i < len(A) and A[i][c] == 0: i += 1
        if i == len(A): continue
        A[r], A[i] = A[i], A[r]
        iv = 1 / A[r][c]
        A[r] = [v * iv for v in A[r]]
        for i2 in range(len(A)):
            if i2 != r and A[i2][c] != 0:
                f = A[i2][c]; Ar = A[r]
                A[i2] = [a - f * b for a, b in zip(A[i2], Ar)]
        piv.append(c); r += 1
        if r == len(A): break
    return A[:r], piv

def rank(M): return len(rref(M)[1]) if M else 0

def kernel(M, n):
    if not M: return [[Fr(int(i == j)) for i in range(n)] for j in range(n)]
    R, piv = rref(M)
    ps = set(piv); out = []
    for j in range(n):
        if j in ps: continue
        v = [Fr(0)] * n; v[j] = Fr(1)
        for i, pc in enumerate(piv): v[pc] = -R[i][j]
        out.append(v)
    return out

def det(M):
    A = [[Fr(v) for v in row] for row in M]; n = len(A); d = Fr(1)
    for c in range(n):
        i = c
        while i < n and A[i][c] == 0: i += 1
        if i == n: return Fr(0)
        if i != c: A[c], A[i] = A[i], A[c]; d = -d
        d *= A[c][c]; iv = 1 / A[c][c]
        for i2 in range(c + 1, n):
            if A[i2][c] != 0:
                f = A[i2][c] * iv
                A[i2] = [a - f * b for a, b in zip(A[i2], A[c])]
    return d

def matmul(A, B):
    Bt = list(zip(*B))
    return [[sum((a * b for a, b in zip(row, col)), Fr(0)) for col in Bt] for row in A]

def basis(rows):
    return rref(rows)[0] if rows else []

# ------------------------------------------------------------------ linear algebra over Q(theta)
class NF:
    """Q[c]/(F), F monic irreducible, elements = tuples of d Fractions (power basis)."""
    def __init__(self, F):  # F: list of Fractions, low to high, monic
        self.F = F; self.d = len(F) - 1
    def zero(self): return (Fr(0),) * self.d
    def one(self): return (Fr(1),) + (Fr(0),) * (self.d - 1)
    def const(self, a): return (Fr(a),) + (Fr(0),) * (self.d - 1)
    def theta(self):
        if self.d == 1: return (-self.F[0],)
        return (Fr(0), Fr(1)) + (Fr(0),) * (self.d - 2)
    def add(self, a, b): return tuple(u + v for u, v in zip(a, b))
    def sub(self, a, b): return tuple(u - v for u, v in zip(a, b))
    def mul(self, a, b):
        d = self.d; p = [Fr(0)] * (2 * d - 1)
        for i, u in enumerate(a):
            if u == 0: continue
            for j, v in enumerate(b):
                if v: p[i + j] += u * v
        for k in range(2 * d - 2, d - 1, -1):  # reduce t^k = -sum F_j t^(k-d+j)
            ck = p[k]
            if ck:
                for j in range(d): p[k - d + j] -= ck * self.F[j]
                p[k] = Fr(0)
        return tuple(p[:d])
    def iszero(self, a): return all(u == 0 for u in a)
    def inv(self, a):
        # solve a * z = 1: multiplication matrix columns = a * theta^j
        d = self.d; cols = []; e = self.one(); th = self.theta() if d > 1 else None
        basis_el = [self.one()]
        for j in range(1, d): basis_el.append(self.mul(basis_el[-1], th))
        cols = [self.mul(a, be) for be in basis_el]
        Mrows = [[cols[j][i] for j in range(d)] + [Fr(int(i == 0))] for i in range(d)]
        R, piv = rref(Mrows)
        assert piv == list(range(d)), 'non-invertible element in a field?'
        return tuple(R[i][d] for i in range(d))

def kernel_nf(K, M, n):
    """kernel over K of M (rows of K-elements), returns list of vectors (lists of K-elements)"""
    A = [list(row) for row in M]; piv = []; r = 0
    for c in range(n):
        i = r
        while i < len(A) and K.iszero(A[i][c]): i += 1
        if i == len(A): continue
        A[r], A[i] = A[i], A[r]
        iv = K.inv(A[r][c])
        A[r] = [K.mul(v, iv) for v in A[r]]
        for i2 in range(len(A)):
            if i2 != r and not K.iszero(A[i2][c]):
                f = A[i2][c]
                A[i2] = [K.sub(a, K.mul(f, b)) for a, b in zip(A[i2], A[r])]
        piv.append(c); r += 1
        if r == len(A): break
    ps = set(piv); out = []
    for j in range(n):
        if j in ps: continue
        v = [K.zero() for _ in range(n)]; v[j] = K.one()
        for i, pc in enumerate(piv): v[pc] = K.sub(K.zero(), A[i][j])
        out.append(v)
    return out

# ------------------------------------------------------------------ polynomials
def Jp(v):
    D = len(v); assert v[-1] == 0
    out = [Fr(0)] * D
    for m in range(D - 1): out[m + 1] = Fr(v[m]) / (m + 2)
    return out

def tp(v):
    D = len(v); assert v[-1] == 0
    out = [Fr(0)] * D
    for m in range(D - 1): out[m + 1] = Fr(v[m])
    return out

class Space:
    def __init__(self, Wrows):
        Wrows = [[Fr(a) for a in r] for r in Wrows]
        assert all(r[-1] == 0 for r in Wrows), 'W must lie in V_k (top coefficient 0)'
        self.D = len(Wrows[0])
        self.W = basis(Wrows); self.x = x = len(self.W)
        JW = [Jp(w) for w in self.W]; tW = [tp(w) for w in self.W]
        self.B1, piv = rref(self.W + JW + tW)
        self.m = m = len(self.B1); self.b = m - x
        def coords(v):
            c = [v[p] for p in piv]
            # verify
            s = [sum((c[i] * self.B1[i][j] for i in range(m)), Fr(0)) for j in range(self.D)]
            assert s == list(v), 'coordinate error'
            return c
        self.Rm = [coords(w) for w in self.W]     # x rows, m cols: (R phi)_j = Rm[j] . phi
        self.Sm = [coords(w) for w in JW]
        self.Tm = [coords(w) for w in tW]
        self.mono = any(rank(self.W + [[Fr(int(i == a)) for i in range(self.D)]]) == x for a in range(self.D))
        self.HJ = rank(self.W + JW) == m
        self.wt = rank(self.W + tW) - x

    # images
    def R(self, phi): return [sum((a * b for a, b in zip(r, phi)), Fr(0)) for r in self.Rm]
    def S(self, phi): return [sum((a * b for a, b in zip(r, phi)), Fr(0)) for r in self.Sm]
    def T(self, phi): return [sum((a * b for a, b in zip(r, phi)), Fr(0)) for r in self.Tm]

    def pencil(self, Sb):
        """M0, M1 (lists of rows) for unknowns (phi (m), y (s))"""
        x, m, s = self.x, self.m, len(Sb)
        RSb = [[sum((a * b for a, b in zip(self.Rm[j], g)), Fr(0)) for g in Sb] for j in range(x)]
        SSb = [[sum((a * b for a, b in zip(self.Sm[j], g)), Fr(0)) for g in Sb] for j in range(x)]
        TSb = [[sum((a * b for a, b in zip(self.Tm[j], g)), Fr(0)) for g in Sb] for j in range(x)]
        Z = lambda n: [Fr(0)] * n
        M0, M1 = [], []
        for j in range(x):
            M0.append(list(self.Tm[j]) + Z(s)); M1.append(list(self.Rm[j]) + Z(s))
        for j in range(x):
            M0.append(list(self.Sm[j]) + [-v for v in RSb[j]]); M1.append(Z(m + s))
        for j in range(x):
            M0.append(Z(m) + [a + b for a, b in zip(SSb[j], TSb[j])]); M1.append(Z(m) + list(RSb[j]))
        return M0, M1

def at(M0, M1, c):
    return [[a - c * b for a, b in zip(r0, r1)] for r0, r1 in zip(M0, M1)]

def interp(xs, ys):
    c = sp.Symbol('c')
    return sp.Poly(sp.interpolate(list(zip([sp.Rational(v.numerator, v.denominator) if isinstance(v, Fr) else sp.Integer(v) for v in xs],
                                          [sp.Rational(v.numerator, v.denominator) for v in ys])), c), c, domain='QQ')

CSYM = sp.Symbol('c')

def det_poly(A0, A1, rng):
    n = len(A0)
    xs = list(range(n + 1)); ys = [det(at(A0, A1, Fr(v))) for v in xs]
    if all(y == 0 for y in ys): return None
    return interp(xs, ys)

def special_poly(M0, M1, r, N, rng, tries=6):
    """gcd of two nonzero det(P M(c) Q) (r x r); every c with rank M(c) < r is a root."""
    nr = len(M0); polys = []
    for _ in range(tries):
        P = [[Fr(rng.randint(-6, 6)) for _ in range(nr)] for _ in range(r)]
        Q = [[Fr(rng.randint(-6, 6)) for _ in range(r)] for _ in range(N)]
        A0 = matmul(matmul(P, M0), Q); A1 = matmul(matmul(P, M1), Q)
        d = det_poly(A0, A1, rng)
        if d is not None: polys.append(d)
        if len(polys) == 2: break
    if len(polys) < 2:
        raise RuntimeError('random compressions all singular (generic rank wrong?)')
    return sp.gcd(polys[0], polys[1])

def step(sp_, Sb, rng, info=None):
    """returns rational basis of the new functionals (phi-parts over all c), and node info"""
    M0, M1 = sp_.pencil(Sb)
    m, s = sp_.m, len(Sb); N = m + s
    # generic rank: max over a few random points
    r = max(rank(at(M0, M1, Fr(rng.randint(10**6, 10**7), rng.randint(1, 97)))) for _ in range(3))
    new = []
    nodes = []
    if r == 0:
        D = None
    else:
        D = special_poly(M0, M1, r, N, rng)
    # special nodes
    if D is not None and D.degree() > 0:
        _, facs = sp.factor_list(D.as_expr(), CSYM)
        for F, e in facs:
            Fp = sp.Poly(F, CSYM, domain='QQ').monic()
            co = [Fr(int(sp.fraction(a)[0]), int(sp.fraction(a)[1])) for a in reversed(Fp.all_coeffs())]
            K = NF(co)
            th = K.theta()
            Mk = [[K.sub(K.const(a), K.mul(K.const(b1), th)) for a, b1 in zip(r0, r1)] for r0, r1 in zip(M0, M1)]
            ker = kernel_nf(K, Mk, N)
            contrib = []
            for v in ker:
                for j in range(K.d):
                    u = [v[i][j] for i in range(m)]
                    if any(u): contrib.append(u)
            dimk = len(ker)
            nodes.append((str(Fp.as_expr()), K.d, dimk, N - r))
            new += contrib
    # generic part: 2r + 2 rational points, not roots of D
    pts = []; cand = 2
    while len(pts) < 2 * r + 2:
        cv = Fr(cand * 7 + 3, 1 + (cand % 5))
        cand += 1
        if D is not None and D.degree() > 0 and D.eval(sp.Rational(cv.numerator, cv.denominator)) == 0: continue
        pts.append(cv)
    gen = []
    for cv in pts:
        ker = kernel(at(M0, M1, cv), N)
        gen += [v[:m] for v in ker if any(v[:m])]
        gen = basis(gen)
    new += gen
    return basis(Sb + new), dict(r=r, N=N, D=(str(D.as_expr()) if D is not None else None), nodes=nodes, gendim=len(gen))

def closure(sp_, rng, maxlev=20, verbose=False, levels=None):
    Sb = []; dims = []; infos = []
    for lev in range(maxlev):
        Snew, info = step(sp_, Sb, rng)
        infos.append(info)
        if len(Snew) == len(Sb): break
        Sb = Snew; dims.append(len(Sb))
        if levels is not None: levels.append(Sb)
        if verbose: print('  level', lev + 1, 'dim', len(Sb), info, flush=True)
        if len(Sb) == sp_.m: break
    return Sb, dims, infos

def S2capK_in_H(sp_, S2):
    """condition (H) via Prop. 1 (i): every element of S_2 vanishing on W vanishes on tW"""
    # elements y.S2 with R = 0
    s = len(S2)
    if s == 0: return True, 0
    Rrows = [[sum((a * b for a, b in zip(sp_.Rm[j], g)), Fr(0)) for g in S2] for j in range(sp_.x)]
    ker = kernel(Rrows, s)
    bad = 0
    for y in ker:
        phi = [sum((y[l] * S2[l][i] for l in range(s)), Fr(0)) for i in range(sp_.m)]
        if any(sp_.T(phi)): bad += 1
    return bad == 0, len(ker)

def analyze(Wrows, rng, verbose=False):
    S = Space(Wrows)
    lv = []
    Sb, dims, infos = closure(S, rng, verbose=verbose, levels=lv)
    rkW = rank([S.R(phi) for phi in Sb]) if Sb else 0
    out = dict(k=S.D - 1, x=S.x, b=S.b, mono=S.mono, HJ=S.HJ, wt=S.wt, dims=dims,
               closure=(dims[-1] if dims else 0), full=(dims[-1] == S.m if dims else S.m == 0), rkW=rkW)
    # (H) exactly, needs S_2
    if dims:
        out['H'], out['dimS2capK'] = S2capK_in_H(S, lv[min(1, len(lv) - 1)])
    out['levels_bases'] = lv
    out['gen1'] = infos[0]['gendim'] if infos else 0
    out['nodes'] = [inf['nodes'] for inf in infos]
    return out, S, Sb

if __name__ == '__main__':
    rng = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 and sys.argv[1].isdigit() else 1)
    files = [a for a in sys.argv[1:] if not a.isdigit()]
    import time
    for fn in files:
        t0 = time.time()
        W = json.load(open(fn))
        out, S, Sb = analyze(W, rng)
        print(fn.split('/')[-1], 'k=%d x=%d b=%d mono=%d HJ=%d wt=%d levels=%s closure=%d/%d rkW=%d/%d H=%s dimS2capK=%s  (%.1fs)' % (
            out['k'], out['x'], out['b'], out['mono'], out['HJ'], out['wt'], out['dims'], out['closure'], out['x'] + out['b'],
            out['rkW'], out['x'], out.get('H'), out.get('dimS2capK'), time.time() - t0), flush=True)
        for lev, nd in enumerate(out['nodes']):
            print('    step %d special factors (factor, degree, dim ker over Q(theta), generic dim ker): %s' % (lev + 1, nd), flush=True)
