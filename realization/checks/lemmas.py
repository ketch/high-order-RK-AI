"""Exact tests of the individual lemmas, and of what equality forces.  Run from realization/checks: python3 lemmas.py"""
import random
from fractions import Fraction as Fr
from math import factorial as f
from itertools import product
import sympy as sp
from lib import *
P0 = 2 ** 61 - 1; K = Mod(P0); rng = random.Random(7)
r = lambda: rng.randrange(P0)


def det(M):
    M = [list(x) for x in M]; d = Fr(1); n = len(M)
    for j in range(n):
        i = next((i for i in range(j, n) if M[i][j]), None)
        if i is None: return Fr(0)
        if i != j: M[i], M[j] = M[j], M[i]; d = -d
        d *= M[j][j]
        for q in range(j + 1, n):
            g = M[q][j] / M[j][j]; M[q] = [x - g * y for x, y in zip(M[q], M[j])]
    return d


# 1. Gram determinants: weight t(1-t)^m/m! on 1..t^{k-1}, entries ell_m(t^{i+j+1})
for m in range(0, 16):
    for k in range(1, 13):
        assert det([[Fr(f(i + j + 1), f(m + i + j + 2)) for j in range(k)] for i in range(k)]) > 0
print('1 Gram determinants > 0 for m<=15, k<=12 (the proof covers all m,k)')

# 2. triangular lemma: U = smallest (D,A)-invariant subspace containing Dz - alpha A z, z supported where D != 0 => z in U
def invariant_hull(D, A, gens):
    n = len(D); B = basis(K, gens)
    while True:
        new = basis(K, B + [[x * y % P0 for x, y in zip(D, v)] for v in B] + [[sum(A[i][j] * v[j] for j in range(i)) % P0 for i in range(n)] for v in B])
        if len(new) == len(B): return B
        B = new
proper = 0
for t in range(3000):
    n = rng.randint(1, 7); D = [rng.choice([0, 0, 1, 2, 5]) for _ in range(n)]; al = rng.choice([0, 1, 2, 3, r()])
    A = [[rng.choice([0, 0, 1, -1, 2, r()]) if j < i else 0 for j in range(n)] for i in range(n)]
    z = [rng.choice([0, 1, 3, r()]) if D[i] else 0 for i in range(n)]
    g = [(D[i] * z[i] - al * sum(A[i][j] * z[j] for j in range(i))) % P0 for i in range(n)]
    if not any(z): continue
    assert any(g)                                              # U = 0 forces z = 0
    U = invariant_hull(D, A, [g]); assert rank(K, U + [z]) == len(U); proper += len(U) < n
print('2 triangular lemma: ok,', proper, 'cases with a proper subspace U')

# 3. removal of a redundant stage, on a (6,7) method with a planted redundant stage and m = 0,1
def red_once(A, L):
    s = len(A); T = Tab(K, A, L); cur = basis(K, [T.c])
    while True:
        new = basis(K, cur + [T.mulA(v) for v in cur] + [T.mulC(v) for v in cur])
        if len(new) == len(cur): break
        cur = new
    if len(cur) == s - 1: return None
    # last stage that depends on earlier ones (stages >= 2) on all positive-length words
    for i in range(1, s):
        rows = [[v[j] for v in cur] for j in range(1, i)]; tgt = [v[i] for v in cur]
        if not any(tgt): kap = [0] * (i - 1); break
        if rows and rank(K, rows + [tgt]) == rank(K, rows):
            M = [[rows[j][q] for j in range(i - 1)] + [tgt[q]] for q in range(len(cur))]
            # solve M x = rhs
            B, piv, rr = M, [], 0
            for j in range(i - 1):
                h = next((q for q in range(rr, len(B)) if B[q][j] % P0), None)
                if h is None: continue
                B[rr], B[h] = B[h], B[rr]; iv = pow(B[rr][j], -1, P0); B[rr] = [x * iv % P0 for x in B[rr]]
                for q in range(len(B)):
                    if q != rr and B[q][j]: g = B[q][j]; B[q] = [(x - g * y) % P0 for x, y in zip(B[q], B[rr])]
                piv.append(j); rr += 1
            kap = [0] * (i - 1)
            for q, j in enumerate(piv): kap[j] = B[q][-1]
            break
    else: raise AssertionError
    m = i; keep = [j for j in range(s) if j != m]; A2 = []
    for i in keep:
        row = [T.A[i][j] for j in range(s)]
        for j in range(1, m): row[j] = (row[j] + T.A[i][m] * kap[j - 1]) % P0
        row = [row[j] for j in keep]; row[0] = (T.c[i] - sum(row[1:])) % P0 if i else 0; A2.append(row)
    L2 = list(T.L)
    for j in range(1, m): L2[j] = (L2[j] + T.L[m] * kap[j - 1]) % P0
    return A2, [L2[j] for j in keep]
A, b = butcher67()
for trial in range(50):
    pos = rng.randint(1, 6); src = rng.randint(1, pos)       # insert a copy of stage src+... after it, splitting the weights
    T = Tab(K, A, b); s = 7; split = lambda x: (lambda u: (u, (x - u) % P0))(r())
    ins = pos + 1; A2 = []
    cp = rng.randint(1, pos)                                  # duplicate stage index cp (0-based) placed at ins
    col = lambda row: (lambda u, w: row[:cp] + [u] + row[cp + 1:ins] + [w] + row[ins:])(*split(row[cp]))
    for i in range(s + 1):
        if i == ins: base = list(T.A[cp]); A2.append(base[:ins] + [0] + base[ins:])
        else:
            row = T.A[i if i < ins else i - 1]; A2.append(col(list(row)) if i > ins else list(row[:ins]) + [0] + list(row[ins:]))
    L2 = col(list(T.L)); T2 = Tab(K, A2, L2); assert T2.residual(6) == 0 and not T2.irreducible()
    A3, L3 = red_once(A2, L2); T3 = Tab(K, A3, L3)
    miss = (1 - sum(L3)) % P0; L3[0] = (L3[0] + miss) % P0; T3 = Tab(K, A3, L3); assert T3.s == 7 and T3.residual(6) == 0 and T3.irreducible()
print('3 redundant-stage removal keeps all word tests (after resetting the first weight)')

# 4. lemma "abscissae": the final contradiction as a determinant; and tableaux with C F_4 in F_4
xi, eta = sp.symbols('xi eta')
M = sp.Matrix([[xi ** (k + 1) / sp.Integer(k + 1), xi ** k, eta ** (k + 1) / sp.Integer(k + 1)] for k in (1, 2, 3)])
print('4 a_eta = mu a_xi + beta lambda_xi + alpha e_1 on c, c^2, c^3 has augmented determinant', sp.factor(M.det()))
def solve_mod(M):
    """random solution of the augmented system M over F_P0"""
    B = [list(x) for x in M]; n = len(B[0]) - 1; piv = []; rr = 0
    for j in range(n):
        h = next((q for q in range(rr, len(B)) if B[q][j] % P0), None)
        if h is None: continue
        B[rr], B[h] = B[h], B[rr]; iv = pow(B[rr][j], -1, P0); B[rr] = [x * iv % P0 for x in B[rr]]
        for q in range(len(B)):
            if q != rr and B[q][j]: g = B[q][j]; B[q] = [(x - g * y) % P0 for x, y in zip(B[q], B[rr])]
        piv.append(j); rr += 1
    assert all(b[-1] % P0 == 0 for b in B[rr:]), 'inconsistent'
    x = [r() for _ in range(n)]; free = [j for j in range(n) if j not in piv]
    for q, j in enumerate(piv): x[j] = (B[q][-1] - sum(B[q][k] * x[k] for k in free)) % P0
    return x
seen = set()
for trial in range(10):
    nT = 7 + trial % 3; n0 = 1 + nT; A = [[r() if 0 < i and j < i else 0 for j in range(n0)] for i in range(n0)]   # stages 2..n0 generic
    for new in range(4):                                      # regular stages: integrate all words of length <= 3 exactly
        n = len(A); T = Tab(K, A); E, F, N = T.EFN(3); x = r()
        eq = [list(v) + [0] for v in F[3]] + [[pow(c, k, P0) for c in T.c] + [pow(x, k + 1, P0) * pow(k + 1, -1, P0)] for k in range(4)]
        a = solve_mod(eq); A = [row + [0] for row in A] + [a + [0]]
    T = Tab(K, A); E, F, N = T.EFN(5); U = F[4]
    assert all(T.contains(U, T.mulC(v)) for v in U) and len(N[4]) == 0 and len(U) == nT
    ab = [x for x in sorted(set(T.c)) if not T.contains(U, [int(y == x) for y in T.c])]     # represented abscissae
    assert len(ab) == 5 and 0 in ab and set(ab) == {0, *T.c[n0:]}
    assert len(F[5]) - len(F[4]) >= 2; seen.add((T.s, len(F[4]), len(F[5]), len(N[5]), T.irreducible()))
print('  tableaux with CF_4 in F_4 and separation through 4: (s, dim F_4, dim F_5, dim N_5, irreducible) =', sorted(seen))

# 5. equality consequences for even p = 2q, h_1 = 0, m = 0, e_s in E_q:
#    e_s - 2 b_s c P_q'(2c-1) in F_q;  N_{q+1} = {P : deg <= q+1, P(0)=0, int t^a P = 0, a <= q-2}, dimension 2
t = sp.symbols('t')
def eq_check(name, Kx, A, b, p):
    q = p // 2; T = Tab(Kx, A, b); s = T.s; PP = Kx.P; E, F, N = T.EFN(q + 1); V = T.V(q - 2)
    es = [0] * (s - 1) + [1]; assert T.contains(E[q], es)
    Q = sp.Poly(sp.expand(2 * t * sp.diff(sp.legendre(q, t), t).subs(t, 2 * t - 1)), t).all_coeffs()[::-1]
    g = [sum(Kx.conv(Fr(int(a.p), int(a.q))) * pow(c, i, PP) for i, a in enumerate(Q)) % PP for c in T.c]
    assert T.contains(F[q], [(e - T.L[-1] * x) % PP for e, x in zip(es, g)])
    assert len(N[q + 1]) == 2
    for P in N[q + 1]:
        assert P[0] % PP == 0 and all(sum(x * pow(i + a + 1, -1, PP) for i, x in enumerate(P)) % PP == 0 for a in range(q - 1))
    print('5', name, 'ok: dim E_q + dim V_{q-2} =', len(E[q]) + len(V[q - 2]), 's =', s)
eq_check('Butcher (6,7)', K, *butcher67(), 6)
P = P0
while True:
    P -= 2
    if P % 4 == 3 and mp.libmp.isprime(P) and sqrt_mod(21, P): break
K8 = Mod(P); eq_check('Cooper-Verner (8,11)', K8, *cooper_verner(sqrt_mod(21, P), lambda n, d: K8.conv(Fraction(n, d))), 8)
P, A, b = stepanov_mod('../../data/stepanov15_order10.txt'); eq_check('Stepanov (10,15)', Mod(P), A, b, 10)

# 6. formal part at (10,14): N_6 = <t(t-1)q, J(tq)>, q = P_5'(2t-1), and the spaces N_7, N_8, N_9 generated from it
q = sp.expand(sp.diff(sp.legendre(5, t), t).subs(t, 2 * t - 1)); J = lambda g: sp.integrate(sp.expand(g), (t, 0, t))
assert sp.integrate(t * q, (t, 0, 1)) == sp.Rational(1, 2) and q.subs(t, 1) == 15 and q.subs(t, 0) == 15
G = [sp.expand(t * (t - 1) * q), sp.expand(J(t * q))]
rk = lambda L: sp.Matrix([[sp.Poly(g, t).coeff_monomial(t ** i) for i in range(10)] for g in L]).rank()
dims = [rk(G)]; top = 3
for k in (6, 7, 8, 9):
    for g in G: assert g.subs(t, 0) == 0 and all(sp.integrate(sp.expand(t ** a * g), (t, 0, 1)) == 0 for a in range(9 - k + 1))
    assert dims[-1] == k - (9 - k + 1), 'not the whole allowed space'
    if k < 9: G = G + [sp.expand(t * g) for g in G] + [sp.expand(J(g)) for g in G]; dims.append(rk(G))
print('6 dim N_6..N_9 at (10,14):', dims, '-> dim F_6..F_9 =', [e - (k + 1) + n for k, e, n in zip((6, 7, 8, 9), (12, 13, 14, 14), dims)])
