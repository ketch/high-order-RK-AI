"""Independent checks for realization/connections/CONNECTIONS.md (written before reading the author's scripts).
Run: python3 connections.py [path to Zhang's erk-continuous-five-eight/prefix.json]"""
import sys, random
from fractions import Fraction as Fr
from itertools import product
import numpy as np, mpmath as mp
from lib import Mod, MP, Tab, basis, rank, load, stepanov_mod, butcher56, butcher67, exact18_mod

# ------------------------------------------------------------------ noncommutative polynomials in M_0, M_1, ... (dict word -> coefficient)
wt = lambda w: sum(k + 1 for k in w)
def add(P, Q, f=1):
    R = dict(P)
    for w, x in Q.items():
        R[w] = R.get(w, 0) + f * x
        if R[w] == 0: del R[w]
    return R
def left(lam, P, wmax):
    """(sum_k lam[k] M_k) P, keeping weight <= wmax (M_k h^k with the h of the stage derivative: weight k+1)"""
    R = {}
    for k, l in enumerate(lam):
        if l:
            for w, x in P.items():
                if wt(w) + k + 1 <= wmax: R[(k,) + w] = R.get((k,) + w, 0) + l * x
    return R
def exact_flow(p):
    """y(1) from the Taylor recursion m y_m = sum M_k y_{m-1-k}"""
    y = [{(): Fr(1)}]
    for m in range(1, p + 1):
        s = {}
        for k in range(m): s = add(s, {(k,) + w: x for w, x in y[m - 1 - k].items()})
        y.append({w: x / m for w, x in s.items()})
    tot = {}
    for q in y: tot = add(tot, q)
    return tot
def scheme_flow(a, b, lam, wmax):
    k = []
    for i in range(len(b)):
        Y = {(): Fr(1)}
        for j in range(i): Y = add(Y, k[j], a[i][j]) if a[i][j] else Y
        k.append(left(lam[i], Y, wmax))
    y = {(): Fr(1)}
    for i in range(len(b)): y = add(y, k[i], b[i]) if b[i] else y
    return y
def solve(M, rhs):
    """one exact solution (free unknowns 0); asserts consistency"""
    B = [list(r) + [z] for r, z in zip(M, rhs)]; n = len(M[0]); piv = []; rr = 0
    for j in range(n):
        h = next((q for q in range(rr, len(B)) if B[q][j]), None)
        if h is None: continue
        B[rr], B[h] = B[h], B[rr]; v = B[rr][j]; B[rr] = [x / v for x in B[rr]]
        for q in range(len(B)):
            if q != rr and B[q][j]: g = B[q][j]; B[q] = [x - g * y for x, y in zip(B[q], B[rr])]
        piv.append(j); rr += 1
    assert all(r[-1] == 0 for r in B[rr:]), 'inconsistent'
    x = [Fr(0)] * n
    for q, j in enumerate(piv): x[j] = B[q][-1]
    return x

print('--- 1c. five-stage scheme')
F = Fr; c = [F(0), F(1, 2), F(1, 3), F(2, 3), F(1)]; b = [F(37, 240), F(7, 15), F(9, 80), F(9, 80), F(37, 240)]
a = [[], [F(1, 2)], [F(1, 9), F(2, 9)], [F(-16, 9), F(4, 9), F(2)], [F(26, 37), F(38, 37), F(-36, 37), F(9, 37)]]
l2 = [F(x, 823) for x in (-79, 237, 139, 401, 747)]
assert [sum(r, F(0)) for r in a] == c
A1 = c; bA = [sum(b[i] * a[i][j] for i in range(j + 1, 5)) for j in range(5)]
print('D(1) holds:', bA == [b[i] * (1 - c[i]) for i in range(5)])
# functionals on t^3, t^4 from the words containing M_3 or M_4: M_3, M_3 M_0, M_0 M_3, M_4
ex = exact_flow(5); assert len(ex) == 32
l3 = solve([b, [b[i] * A1[i] for i in range(5)], bA], [ex[(3,)], ex[(3, 0)], ex[(0, 3)]]); l4 = solve([b], [ex[(4,)]])
lam = [[F(1), c[i], l2[i], l3[i], l4[i]] for i in range(5)]
num = scheme_flow(a, b, lam, 5); bad = {w for w in set(ex) | set(num) if ex.get(w, 0) != num.get(w, 0)}
print('words of weight 1..5:', len(ex) - 1, ' wrong coefficients:', bad); assert not bad
rk = scheme_flow(a, b, [[x ** k for k in range(5)] for x in c], 5); print('same A, b with point values (RK):', sum(ex.get(w, 0) != rk.get(w, 0) for w in set(ex) | set(rk)), 'wrong')
# convergence on y' = M(t) y, M(t) = cos(3t) P + exp(-t) Q + S/(1+t), one functional = combination of samples at five nodes
mp.mp.dps = 40; rng = random.Random(5); n = 3
P, Q, S = (mp.matrix(n, n) for _ in range(3))
for X in (P, Q, S):
    for i in range(n):
        for j in range(n): X[i, j] = mp.mpf(rng.randint(-9, 9)) / 10
Mt = lambda t: mp.cos(3 * t) * P + mp.exp(-t) * Q + S / (1 + t)
xs = [F(0), F(1, 4), F(1, 2), F(3, 4), F(1)]; W = [solve([[x ** k for x in xs] for k in range(5)], lam[i]) for i in range(5)]
q = lambda x: mp.mpf(x.numerator) / x.denominator
def integrate(N, T=mp.mpf(1)):
    y = mp.matrix([1, -1, mp.mpf(1) / 2]); h = T / N
    for m in range(N):
        G = [Mt((m + q(x)) * h) for x in xs]; ks = []
        for i in range(5):
            Y = y.copy()
            for j in range(i): Y += h * q(a[i][j]) * ks[j]
            X = mp.zeros(n)
            for w, g in zip(W[i], G): X += q(w) * g
            ks.append(X * Y)
        for i in range(5): y += h * q(b[i]) * ks[i]
    return y
def taylor_ref(T=mp.mpf(1), N=20, K=30):
    y = mp.matrix([1, -1, mp.mpf(1) / 2]); h = T / N
    for m in range(N):
        t0 = m * h; mk = [3 ** k * mp.cos(3 * t0 + k * mp.pi / 2) / mp.factorial(k) * P + (-1) ** k * mp.exp(-t0) / mp.factorial(k) * Q + (-1) ** k / (1 + t0) ** (k + 1) * S for k in range(K)]
        ys = [y]
        for r in range(1, K + 1):
            s = mp.zeros(n, 1)
            for k in range(r): s += mk[k] * ys[r - 1 - k]
            ys.append(s / r)
        y = mp.zeros(n, 1)
        for r in range(K, -1, -1): y = y * h + ys[r]
    return y
ref = taylor_ref(); assert mp.norm(ref - taylor_ref(N=25)) < mp.mpf('1e-25')
er = [mp.norm(integrate(N) - ref) for N in (10, 20, 40, 80, 160)]; print('errors', [mp.nstr(e, 4) for e in er], 'orders', [mp.nstr(mp.log(er[i] / er[i + 1], 2), 5) for i in range(4)])

print('--- 1d. divide and conquer')
def dc(p):
    """explicit scheme for y_0..y_p. Every y_m is a row (coefficient of y0, coefficients of earlier products)."""
    stages = []                                        # (input row over {y0, products}, functional on M_0..M_{p-1})
    acc = [{} for _ in range(p + 1)]                   # right-hand side of m y_m as a combination of products
    y = [None] * (p + 1); y[0] = {'y0': Fr(1)}
    def comb(B, v, f):
        for k_, x in v.items(): B[k_] = B.get(k_, 0) + f * x
    def rec(lo, hi):
        if hi - lo == 1:
            if lo: y[lo] = {k_: x / lo for k_, x in acc[lo].items()}
            return
        mid = lo + (hi - lo) // 2; rec(lo, mid); n1, n2 = mid - lo, hi - mid; N = n1 + n2 - 1
        # r_{mid+i} = sum_{j<n1} M_{n1-1+i-j} y_{lo+j}, i<n2: transpose of polynomial multiplication, N points x_r
        pts = [Fr(x) for x in range(N)]
        # Toeplitz matrix T_ij = M_{n1-1+i-j}; with g_d = M_d, d=0..N-1: sum_d g_d t^d. Write g_d = sum_r G_r x_r^d (Vandermonde), then T_ij = sum_r G_r x_r^{n1-1-j} x_r^i
        inv = [solve([[x ** d for x in pts] for d in range(N)], [Fr(int(d == e)) for d in range(N)]) for e in range(N)]   # inv[e][r]: G_r = sum_e inv[e][r] M_e
        for r in range(N):
            inp = {}
            for j in range(n1): comb(inp, y[lo + j], pts[r] ** (n1 - 1 - j))
            stages.append((inp, [inv[e][r] for e in range(N)])); me = len(stages) - 1
            assert all(k_ == 'y0' or k_ < me for k_ in inp)                              # explicit
            for i in range(n2): comb(acc[mid + i], {me: Fr(1)}, pts[r] ** i)
        rec(mid, hi)
    rec(0, p + 1); return stages, y
def Scount(n): return 0 if n == 1 else Scount(n // 2) + Scount(n - n // 2) + n - 1
for p in range(1, 8):
    st, y = dc(p); assert len(st) == Scount(p + 1); vals = {'y0': {(): Fr(1)}}
    for i, (inp, l) in enumerate(st):
        Y = {}
        for k_, x in inp.items(): Y = add(Y, vals[k_], x) if x else Y
        vals[i] = left(l, Y, p + 3)
    tot = {}
    for ym in y:
        for k_, x in ym.items(): tot = add(tot, vals[k_], x) if x else tot
    e = exact_flow(p); assert {w: x for w, x in tot.items() if wt(w) <= p} == e
    print(f'p={p}: {len(st)} products = S({p+1}), explicit, all {len(e)-1} words exact; words of weight p+1..p+3 present: {any(wt(w) > p for w in tot)}')
assert all(Scount(2 ** r) == r * 2 ** r - 2 ** r + 1 for r in range(1, 12))
print('S(p+1):', {p: Scount(p + 1) for p in (10, 14, 16, 20, 32, 64)}, ' (p^2-2p+8)/4:', {p: (p * p - 2 * p + 8) / 4 for p in (10, 14, 16, 20, 32, 64)})

print('--- 1a. truncated series: attainment with 2p-1 stages')
for p in range(1, 5):
    s = 2 * p - 1; x = [Fr(i) for i in range(s)]; V = [[z ** d for z in x] for d in range(s)]
    Li = [solve([[x[i] ** d for d in range(s)] for i in range(s)], [Fr(int(i == j)) for i in range(s)]) for j in range(s)]   # Li[j][d]: coefficients of Lagrange polynomials
    Am = [[sum(Li[j][d] * x[i] ** (d + 1) / (d + 1) for d in range(p - 1)) for j in range(s)] for i in range(s)]; bm = [sum(Li[j][d] / (d + 1) for d in range(p)) for j in range(s)]
    # coefficient of a word (k1,...,kr): b C^k1 A C^k2 A ... C^kr 1
    def coef(w):
        v = [Fr(1)] * s
        for n_, k_ in enumerate(reversed(w)):
            if n_: v = [sum(Am[i][j] * v[j] for j in range(s)) for i in range(s)]
            v = [x[i] ** k_ * v[i] for i in range(s)]
        return sum(bi * vi for bi, vi in zip(bm, v))
    e = exact_flow(p); cnt = 0
    for L in range(1, p + 3):
        for w in product(range(p), repeat=L): cnt += 1; assert coef(w) == e.get(w, 0), (p, w)
    print(f'p={p}: s={s}, {cnt} words of length <= {p+2} in M_0..M_{p-1}: exact up to weight p, zero above')

print('--- 3. defects and test rows')
def free_words(n): return [''.join(w) for k in range(n + 1) for w in product('AC', repeat=k)]
def act(T, w, v):
    for z in reversed(w): v = T.mulA(v) if z == 'A' else T.mulC(v)
    return v
def ract(T, u, w):
    for z in w: u = T.rowA(u) if z == 'A' else T.rowC(u)
    return u
def Rv(T, v): return [T.K.red(x - y - z) for x, y, z in zip(T.mulC(T.mulA(v)), T.mulA(T.mulC(v)), T.mulA(T.mulA(v)))]
def rR(T, u): return [T.K.red(x - y - z) for x, y, z in zip(T.rowA(T.rowC(u)), T.rowC(T.rowA(u)), T.rowA(T.rowA(u)))]
def moment_of(w):
    """kernel polynomial of f -> int what f, as its values on t^0..t^6"""
    out = []
    for e0 in range(8):
        k, l = e0, Fr(1)
        for z in reversed(w): k += 1; l = l / k if z == 'A' else l
        out.append(l / (k + 1))
    return out
def Vfull(T, j):
    """rows b q, q a combination of words of length <= j+1 with zero exact functional (m = 0)"""
    K = T.K; W_ = free_words(j + 1); mom = [[K.conv(x) for x in moment_of(w)] for w in W_]; rows = [ract(T, T.L, w) for w in W_]
    from lib import elim
    _, B = elim(K, [m + r for m, r in zip(mom, rows)], [range(8), range(8, 8 + T.s)]); return [r[8:] for r in B]
def same(K, X, Y_): return rank(K, X) == rank(K, Y_) == rank(K, X + Y_)
K = Mod(2 ** 61 - 1); rr = random.Random(3)
def rtab(s, zero=0.0): 
    return [[rr.randrange(K.P) if j < i and rr.random() >= zero else 0 for j in range(s)] for i in range(s)]
def defects(T, k):
    one = [K_.conv(1) for K_ in [T.K] * T.s]; G1 = [act(T, u, Rv(T, act(T, v, one))) for u in free_words(k - 2) for v in free_words(k - 2 - len(u))]
    qj = lambda j: [T.K.red(x - y * T.K.conv(Fr(1, j))) for x, y in zip(T.mulA(act(T, 'C' * (j - 1), one)), act(T, 'C' * j, one))]
    G2 = [act(T, w, qj(j)) for j in range(2, k + 1) for w in free_words(k - j)]; return G1, G2
for s, z in ((6, .3), (9, 0), (12, .4), (30, 0)):
    T = Tab(K, rtab(s, z)); _, Fk, _ = T.EFN(5); dims = []
    for k in range(2, 6):
        G1, G2 = defects(T, k); assert same(K, G1, Fk[k] or [[0] * s]) and same(K, G2, Fk[k] or [[0] * s]); dims.append(len(Fk[k]))
    print(f'random tableau s={s}: F_k = span(u R v 1) = span(w q_j), k=2..5, dims', dims)
T = Tab(K, rtab(40), [rr.randrange(K.P) for _ in range(40)]); h1, h2 = T.h12()
rhs = [K.red(-x - y + z) for x, y, z in zip(rR(T, T.L), T.rowA(h1), T.rowY(h1))]; assert h2 == rhs; print('h2 = -bR - h1 A + h1 Y: ok')
V = T.V(3); VF = [Vfull(T, j) for j in range(4)]; print('generic dims V_j', [len(v) for v in V], 'Vfull_j', [len(v) for v in VF]); assert all(same(K, VF[j] + V[j], VF[j]) for j in range(4))
ROOT = '../../'
def methods():
    A, b_ = butcher67(); yield '(6,7)', Mod(2 ** 61 - 1), A, b_, 6
    P_, A, b_ = stepanov_mod(ROOT + 'data/stepanov15_order10.txt'); yield '(10,15) Stepanov', Mod(P_), A, b_, 10
    P_, A, b_ = exact18_mod(ROOT + 'analysis/certify18/s18_p11_exact_lob18_k156A.txt'); yield '(11,18)', Mod(P_), A, b_, 11  # s18_p11_exact_lob18_k156A.txt removed 2026-12-12; see realization/cleanup/METHODS.md
    mp.mp.dps = 85
    for f in ('reduced_seed2_57_mp150', 'typeA_fixed_mp1500', 'hpproj_khashin_j1', 'hpproj_khashin_j3', 'hpproj_khashin_j9', 'hpproj_moenius0_j11', 'hpproj_moenius10_j4', 'hpproj_moenius15_j9', 'hpproj_moenius3_j9'):
        yield f, MP('1e-40'), *load(ROOT + f'search/solutions/s13_p9_{f}.txt', 13), 9
for nm, Kx, A, b_, p in methods():
    T = Tab(Kx, A, b_); assert T.residual(p) == 0 if isinstance(Kx, Mod) else T.residual(p) < Kx.tol
    J_ = min(p - 2, 6); E, Fk, N = T.EFN(p - 2); V = T.V(J_); VF = [Vfull(T, j) for j in range(J_ + 1)]
    for j in range(J_ + 1):
        assert all(Kx.iszero(T.dot(u, v)) for u in VF[j] for v in E[p - 2 - j])
        assert rank(Kx, VF[j] + V[j]) == len(VF[j]) if VF[j] else not V[j]
    q_ = p // 2; jj = p - 2 - q_
    print(nm, 'V', [len(v) for v in V], 'Vfull', [len(v) for v in VF], f'dim E_{q_} + dim Vfull_{jj} =', len(E[q_]) + len(VF[jj]), 's =', T.s, Kx.info)

if len(sys.argv) > 1:
    print('--- 2. eight-stage continuous order-5 tableau (Zhang, erk-continuous-five-eight/prefix.json)')
    import json
    d = json.load(open(sys.argv[1])); A = [[Fr(x) for x in r] + [Fr(0)] * (8 - len(r)) for r in d['A']]; Pi = [[Fr(x) for x in r] for r in d['Pi']]
    K = Mod(2 ** 61 - 1); T = Tab(K, A); lev = T.words(4); n_ = 0
    for k, lv in enumerate(lev):                       # the file stores b'(theta) = sum_r Pi[r] theta^r; need b'(theta).w1 = l theta^k
        for v, l in lv:
            n_ += 1
            for r_, row in enumerate(Pi): assert K.red(T.dot([K.conv(x) for x in row], v) - (l if r_ == k else 0)) == 0
    E, Fk, N = T.EFN(4); print(f'{n_} caterpillar conditions hold for every theta; dim E', [len(x) for x in E], 'dim F', [len(x) for x in Fk], 'irreducible', T.irreducible())
