"""Endpoint fibres, second step: at each root G* of the gcd from endpoint_det.py (exact, in
K = Q[G]/(phi) for each irreducible factor phi), test whether coordinate vectors of guard
monomials lie in the row space of the projected matrices:
  g side, M(G*) (126 x 70, quartic monomials in g; q eliminated): if e_m is in the row space,
    every solution g has m(g) = 0.  Targets: g5^4; and the pair g1 g5^3, g2 g5^3.
  q side, N(G*) (126 x 56, quintic monomials in q; g eliminated by 5x5 minors): targets q1^a q4^(5-a),
    a = 1..4, q1^5, q4^5.
A root is excluded if g5 = 0, or g1 = g2 = 0 (with g5 != 0), or q1 q4 = 0 is forced: these contradict
g5 = r4 != 0, g1 = -H r1 with g2 = r1 = 1 at H = 0, q1 = 1, q4 != 0.
Usage: endpoint_roots.py w0 gcd.json"""
import sys, json, itertools
from fractions import Fraction as Fr
import sympy as sp
from forms import *
w0 = int(sys.argv[1]); info = json.load(open(sys.argv[2]))

class Kf:
    def __init__(self, phi):     # phi: integer coefficients ascending
        lc = Fr(phi[-1]); self.m = [Fr(c) / lc for c in phi]; self.n = len(phi) - 1
    def mul(self, a, b):
        n = self.n; r = [Fr(0)] * (2 * n - 1)
        for i, x in enumerate(a):
            if x:
                for j, y in enumerate(b):
                    if y: r[i + j] += x * y
        for d in range(2 * n - 2, n - 1, -1):
            c = r[d]
            if c:
                for i in range(n + 1): r[d - n + i] -= c * self.m[i]
        return tuple(r[:n])
    def c(self, x): return tuple([Fr(x)] + [Fr(0)] * (self.n - 1))
    def gen(self): return tuple([Fr(0), Fr(1)] + [Fr(0)] * (self.n - 2)) if self.n > 1 else (-self.m[0],)
    def inv(self, a):
        n = self.n
        Mt = sp.Matrix(n, n, lambda i, j: sp.Rational(self.mul(a, tuple(Fr(1) if k == j else Fr(0) for k in range(n)))[i].numerator,
                                                       self.mul(a, tuple(Fr(1) if k == j else Fr(0) for k in range(n)))[i].denominator))
        x = Mt.LUsolve(sp.Matrix([1] + [0] * (n - 1)))
        return tuple(Fr(int(sp.fraction(v)[0]), int(sp.fraction(v)[1])) for v in x)
    def zero(self, a): return all(x == 0 for x in a)
    def add(self, a, b): return tuple(x + y for x, y in zip(a, b))
    def sub(self, a, b): return tuple(x - y for x, y in zip(a, b))

def det_k(K, A):
    A = [list(r) for r in A]; n = len(A); d = K.c(1)
    for col in range(n):
        p = next((i for i in range(col, n) if not K.zero(A[i][col])), None)
        if p is None: return K.c(0)
        if p != col: A[col], A[p] = A[p], A[col]; d = K.sub(K.c(0), d)
        d = K.mul(d, A[col][col]); inv = K.inv(A[col][col])
        for i in range(col + 1, n):
            if not K.zero(A[i][col]):
                fct = K.mul(A[i][col], inv)
                A[i] = [K.sub(x, K.mul(fct, y)) for x, y in zip(A[i], A[col])]
    return d

def rref_rank(K, rows):
    A = [list(r) for r in rows]; r = 0; ncol = len(A[0]); pivots = []
    for c in range(ncol):
        p = next((i for i in range(r, len(A)) if not K.zero(A[i][c])), None)
        if p is None: continue
        A[r], A[p] = A[p], A[r]
        inv = K.inv(A[r][c]); A[r] = [K.mul(inv, x) for x in A[r]]
        for i in range(len(A)):
            if i != r and not K.zero(A[i][c]):
                fct = A[i][c]; A[i] = [K.sub(x, K.mul(fct, y)) for x, y in zip(A[i], A[r])]
        pivots.append(c); r += 1
    return A[:r], pivots

def in_rowspace(K, R, piv, vec):
    v = list(vec)
    for row, c in zip(R, piv):
        if not K.zero(v[c]):
            fct = v[c]; v = [K.sub(x, K.mul(fct, y)) for x, y in zip(v, row)]
    return all(K.zero(x) for x in v)

# the nine forms at w0 as coefficient tensors C[k][e][i][j] (G^e q_i g_j)
side = sys.argv[3] if len(sys.argv) > 3 else 'L'
qq, rr, f, g = shapes()
gvs = sp.symbols('g1:6'); gg = {j + 1: gvs[j] for j in range(5)}
if side == 'L':
    Fm = central_forms(f, gg) + [B(J(J(qq)), pmul(lin(1 - w), gg))]
else:   # right tail; r renamed q, f renamed g, H renamed G (guards are symmetric)
    Fm = central_forms(gg, g) + [B(pmul(lin(w), gg), J(J(rr)))]
    Fm = [x.subs({**{r[i]: q[i] for i in range(4)}, H: G}, simultaneous=True) for x in Fm]
Fm = [sp.expand(x.subs(w, w0)) for x in Fm]
C = []
for x in Fm:
    P = sp.Poly(x, G, *q, *gvs)
    T = [[[Fr(0)] * 5 for _ in range(4)] for _ in range(2)]
    for mon, c in P.terms():
        e = mon[0]; i = [k for k in range(4) if mon[1 + k]][0]; j = [k for k in range(5) if mon[5 + k]][0]
        T[e][i][j] = Fr(int(sp.fraction(c)[0]), int(sp.fraction(c)[1]))
    C.append(T)
mons_g = [m for m in itertools.product(range(5), repeat=5) if sum(m) == 4]
mons_q = [m for m in itertools.product(range(6), repeat=4) if sum(m) == 5]
pts_g = [list(p) for p in itertools.product(range(-2, 3), repeat=5)][:0]
import random
rnd = random.Random(1)
def unisolvent(mons, nv):
    while True:
        pts = [[rnd.randint(-4, 4) for _ in range(nv)] for _ in range(len(mons))]
        V = sp.Matrix([[sp.prod([sp.Integer(a)**e for a, e in zip(p, m)]) for m in mons] for p in pts])
        if V.det() != 0: return pts, V.inv()
pg, Vg_inv = unisolvent(mons_g, 5)
pq, Vq_inv = unisolvent(mons_q, 4)

for phi, mult in info['factors']:
    K = Kf(phi); Gs = K.gen()
    Lk = [[[K.add(K.c(C[k][0][i][j]), K.mul(K.c(C[k][1][i][j]), Gs)) for j in range(5)] for i in range(4)] for k in range(9)]
    # g side: rows = 4-subsets of forms; value at a point g: det of 4x4 (forms x q-index)
    sub4 = list(itertools.combinations(range(9), 4))
    Eg = []
    for p in pg:
        Lp = [[K.c(0)] * 4 for _ in range(9)]
        for k in range(9):
            for i in range(4):
                acc = K.c(0)
                for j in range(5):
                    if p[j]: acc = K.add(acc, K.mul(Lk[k][i][j], K.c(p[j])))
                Lp[k][i] = acc
        Eg.append([det_k(K, [Lp[k] for k in s]) for s in sub4])
    # M = E^T (V^T)^{-1}: M[row][mono] = sum_pt E[pt][row] * Vinv[mono][pt]
    Mg = [[None] * 70 for _ in range(126)]
    for r in range(126):
        for mi in range(70):
            acc = K.c(0)
            for t in range(70):
                v = Vg_inv[mi, t]
                if v != 0 and not K.zero(Eg[t][r]): acc = K.add(acc, K.mul(Eg[t][r], K.c(Fr(int(v.p), int(v.q)))))
            Mg[r][mi] = acc
    Rg, pivg = rref_rank(K, Mg)
    # q side: rows = 5-subsets; value at q point: det of 5x5 (forms x g-index)
    sub5 = list(itertools.combinations(range(9), 5))
    Eq = []
    for p in pq:
        Lp = [[K.c(0)] * 5 for _ in range(9)]
        for k in range(9):
            for j in range(5):
                acc = K.c(0)
                for i in range(4):
                    if p[i]: acc = K.add(acc, K.mul(Lk[k][i][j], K.c(p[i])))
                Lp[k][j] = acc
        Eq.append([det_k(K, [Lp[k] for k in s]) for s in sub5])
    Mq = [[None] * 56 for _ in range(126)]
    for r in range(126):
        for mi in range(56):
            acc = K.c(0)
            for t in range(56):
                v = Vq_inv[mi, t]
                if v != 0 and not K.zero(Eq[t][r]): acc = K.add(acc, K.mul(Eq[t][r], K.c(Fr(int(v.p), int(v.q)))))
            Mq[r][mi] = acc
    Rq, pivq = rref_rank(K, Mq)
    def e_of(mons, m):
        return [K.c(1) if mm == m else K.c(0) for mm in mons]
    tg = {'g5^4': in_rowspace(K, Rg, pivg, e_of(mons_g, (0, 0, 0, 0, 4))),
          'g1g5^3': in_rowspace(K, Rg, pivg, e_of(mons_g, (1, 0, 0, 0, 3))),
          'g2g5^3': in_rowspace(K, Rg, pivg, e_of(mons_g, (0, 1, 0, 0, 3)))}
    tq = {f'q1^{a}q4^{5-a}': in_rowspace(K, Rq, pivq, e_of(mons_q, (a, 0, 0, 5 - a))) for a in range(0, 6)}
    excl = tg['g5^4'] or (tg['g1g5^3'] and tg['g2g5^3']) or any(v for k_, v in tq.items())
    print(f'w0={w0} factor {phi} (mult {mult}): rank M_g {len(pivg)}/70, rank M_q {len(pivq)}/56;',
          'g-side', tg, 'q-side', {k_: v for k_, v in tq.items() if v}, '-> EXCLUDED' if excl else '-> NOT EXCLUDED', flush=True)
