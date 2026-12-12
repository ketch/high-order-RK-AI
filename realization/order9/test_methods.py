"""Tests of the lemmas of PROOF.md on existing methods and their reflections.  Run from realization/order9:  python3 test_methods.py
Arithmetic: 'exact' = modulo a 61-bit prime (exact method reduced), 'mp' = high-precision numbers with a rank tolerance.  These are tests, not proofs.
The elimination routine, the arithmetic classes and the readers come from ../checks/lib.py."""
import sys, glob, re
sys.path.insert(0, '../checks')
from lib import *
R = '../../'

class Datum:
    """(A, c, eta, b); 0-based stages; A eta = C eta."""
    def __init__(D, K, A, c, eta, b):
        D.K, D.s, D.A, D.c, D.eta, D.b = K, len(A), A, c, eta, b
        assert all(K.iszero(x - y) for x, y in zip(D.Ax(eta), D.Cx(eta))) and not K.iszero(eta[0])
    def Ax(D, v): return [D.K.red(sum((D.A[i][j]*v[j] for j in range(i)), D.K.conv(0))) for i in range(D.s)]
    def Cx(D, v): return [D.K.red(x*y) for x, y in zip(D.c, v)]
    def xA(D, u): return [D.K.red(sum((u[i]*D.A[i][j] for i in range(j+1, D.s)), D.K.conv(0))) for j in range(D.s)]
    def dot(D, u, v): return D.K.red(sum((x*y for x, y in zip(u, v)), D.K.conv(0)))
    def reflect(D):
        K, s = D.K, D.s
        return Datum(K, [[D.A[s-1-j][s-1-i] for j in range(s)] for i in range(s)], [K.red(1 - x) for x in D.c[::-1]], D.b[::-1], D.eta[::-1])
    def h1(D): return [D.K.red(x - y + z) for x, y, z in zip(D.xA(D.b), D.b, D.Cx(D.b))]
    def spaces(D, n):
        """S_k as rows (v | coefficients of 1..t^n)"""
        K, s, z = D.K, D.s, D.K.conv(0); cur = [D.eta + [K.conv(1)] + [z]*n]; D.S = [cur]
        for k in range(n):
            new = list(cur)
            for r in cur:
                v, f = r[:s], r[s:]
                new.append(D.Ax(v) + [z] + [K.red(f[i]*K.conv(Fraction(1, i+1))) for i in range(n)]); new.append(D.Cx(v) + [z] + f[:n])
            cur = basis(K, new); D.S.append(cur)
        st, po = range(s), range(s, s+n+1)
        D.F = [[r[:s] for r in elim(K, B, [po, st])[1]] for B in D.S]
        D.N = [len(elim(K, B, [st, po])[1]) for B in D.S]
        D.E = [len(B) - m for B, m in zip(D.S, D.N)]
    def T(D, n):
        """bases of T_k = span{b w : |w| <= k}"""
        out = [basis(D.K, [D.b])]
        for k in range(n): B = out[-1]; out.append(basis(D.K, B + [D.xA(r) for r in B] + [D.Cx(r) for r in B]))
        return out

def null(K, rows, n):
    """basis of {u in K^n : r u = 0 for all rows r}"""
    M = [[r[i] for r in rows] + [K.conv(int(i == j)) for j in range(n)] for i in range(n)]
    m = len(rows); return [r[m:] for r in elim(K, M, [range(m), range(m, m+n)])[1]]

def test(name, D, p):
    K, s = D.K, D.s
    n = min(6, p-1); D.spaces(n); f = [len(x) for x in D.F]; z = K.iszero
    Tk = D.T(min(4, p-1)); h = all(z(x) for x in D.h1()); msg = []
    E = D.E + [0]*9
    # irreducible: the spaces E_k reach K^s
    cur = [D.eta]
    while True:
        new = basis(K, cur + [D.Ax(v) for v in cur] + [D.Cx(v) for v in cur])
        if len(new) == len(cur): break
        cur = new
    irr = len(cur) == s
    if p % 2:                                                     # Lemma C: T_j kills F_k, j+k = p-1, k > j
        for j in range(1, len(Tk)):
            k = p - 1 - j
            if k > j and k <= n:
                assert all(z(D.dot(v, x)) for v in Tk[j] for x in D.F[k])
                assert len(Tk[j]) >= 2*j + (not h) and f[k] <= s - 1 - 2*j - (not h); msg.append(f'C(j={j},k={k}): dimF_{k}={f[k]}<={s-1-2*j-(not h)}')
    if irr and n >= 5 and D.N[4] == 0 and f[1:5] == [0, 1, 2, 3]:
        # Lemma A
        c = D.c[4]; assert z(D.c[3] - c) and not z(c)
        u = null(K, [x[1:5] for x in D.F[4]], 4); pp = null(K, [x[1:4] for x in D.F[3]], 3); assert len(u) == len(pp) == 1
        u, q = u[0], pp[0]; assert not z(u[3]) and not z(q[2])
        assert all(z(u[i]*(D.c[i+1]-c)) for i in range(4))
        pwr = lambda k, i: D.eta[i]*D.c[i]**k
        m = [K.red(sum(u[i]*pwr(k, i+1) for i in range(4))) for k in range(1, 5)]; t = [K.red(sum(q[i]*pwr(k, i+1) for i in range(3))) for k in range(1, 4)]
        assert not z(m[0]) and all(z(K.red(m[k+1] - c*m[k])) for k in range(3)) and not z(t[0])
        assert all(z(K.red((k+2)*t[k] - (k+1)*c*t[k-1])) for k in (1, 2))
        # Lemma B
        assert rank(K, [x[1:6] for x in D.F[5]]) == 5
        # Lemma D: elements of S_3 that vanish on stages 1..5
        B = elim(K, D.S[3], [range(5), range(5, s+n+1)])[1]; assert len(B) == 1
        g = B[0][s:s+4]; assert z(g[0]) and not z(g[3]) and z(K.red(2*g[2] + 3*c*g[3])) and z(K.red(2*g[1] - c*c*g[3]))     # 2t^3-3ct^2+c^2t
        msg.append('A, B, D hold')
    print(f'{name}: p={p} s={s} irr={irr} h1=0:{h} dimF_1..{n}={f[1:]} dimT_0..={[len(x) for x in Tk]} | ' + '; '.join(msg), flush=True)

def run(name, K, A, b, p):
    T = Tab(K, A, b); r = T.residual(p); assert (r == 0 if isinstance(K, Mod) else r < K.tol), r
    D = Datum(K, T.A, T.c, [K.conv(1)]*T.s, T.L); test(name, D, p)
    if all(K.iszero(x) for x in D.h1()) and not K.iszero(T.L[-1]): test(name + ' reflected', D.reflect(), p)

P = 2**61 - 1
run('Butcher(5,6)', Mod(P), *butcher56(), 5)
run('Butcher(6,7)', Mod(P), *butcher67(), 6)
while True:
    P -= 2
    if P % 4 == 3 and mp.libmp.isprime(P) and sqrt_mod(21, P): break
K = Mod(P); run('Cooper-Verner(8,11)', K, *cooper_verner(sqrt_mod(21, P), lambda n, d: K.conv(Fraction(n, d))), 8)
for f in sorted(glob.glob('../checks/points/cat[57]*.txt')):
    p, s = map(int, re.search(r'cat(\d+)_(\d+)', f).groups()); mp.mp.dps = 95; run(f.split('/')[-1], MP('1e-50'), *load(f, s), p)
for f, s, p, dig in [('search/solutions/s13_p9_reduced_seed2_57_mp150.txt', 13, 9, 140), ('search/solutions/s13_p9_typeA_fixed_mp1500.txt', 13, 9, 200),
        ('search/solutions/s13_p9_hpproj_khashin_j1.txt', 13, 9, 75), ('search/solutions/s13_p9_hpproj_moenius0_j4.txt', 13, 9, 75), ('data/khashin13_order9_refined_S1.txt', 13, 9, 120),
        ('data/zhang16_order10_A1.txt', 16, 10, 65), ('search/solutions/s17_p11_zhang_rkresearch.txt', 17, 11, 34)]:  # data/zhang16_order10_A1.txt removed 2026-12-12; see realization/cleanup/METHODS.md
    mp.mp.dps = dig + 15; run(f.split('/')[-1], MP(mp.mpf(10)**(-int(dig*.62))), *load(R + f, s), p)
P, A, b = stepanov_mod(R + 'data/stepanov15_order10.txt'); run('Stepanov(10,15)', Mod(P), A, b, 10)
print('OK')

# Reflected Lemma D and the pairing used in Step 5, on the (11,17) method, where dim F_4 = 3 on both sides:
# v in T_3 zero on the last five stages, x in E_3 zero on the first five; weight (s2^2)', polynomial (th^2)', th = t(t-c), s2 = (1-t)(t-c').
mp.mp.dps = 49; K = MP(mp.mpf(10)**(-21)); A, b = load(R + 'search/solutions/s17_p11_zhang_rkresearch.txt', 17); s = 17
T = Tab(K, A, b); D = Datum(K, T.A, T.c, [K.conv(1)]*s, T.L); Dr = D.reflect(); D.spaces(3); Dr.spaces(3)
x = elim(K, D.S[3], [range(5), range(5, s+4)])[1][0]; y = elim(K, Dr.S[3], [range(5), range(5, s+4)])[1][0]
v = y[:s][::-1]; c, cc = D.c[4], D.c[s-5]; assert K.iszero(cc - D.c[s-4])
kx = x[s+3]/4; ky = -y[s+3]/4                       # x ~ kx (th^2)',  weight of v (in t) ~ ky (s2^2)'
th2 = lambda t: (t*(t-c))**2; s22 = lambda t: ((1-t)*(t-cc))**2
lhs = D.dot(v, D.Ax(D.Ax(x[:s]))); rhs = -kx*ky*mp.quad(lambda t: th2(t)*s22(t), [0, 1])
print('v A^2 x =', mp.nstr(lhs, 15), '  -k k\' int th^2 s2^2 =', mp.nstr(rhs, 15)); assert abs(lhs - rhs) < 1e-20*(1 + abs(lhs))
comm = [p_ - q_ - r_ for p_, q_, r_ in zip(D.Cx(D.Ax(x[:s])), D.Ax(D.Cx(x[:s])), D.Ax(D.Ax(x[:s])))]
assert K.iszero(D.dot(v, comm)); print('v (CA - AC - A^2) x = 0: OK')
