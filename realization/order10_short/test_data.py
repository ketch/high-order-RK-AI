"""Tests of the steps of PROOF.md on data (not proofs).  Run from this directory: python3 -B test_data.py   (about a minute)
(a) the relaxed 14-stage solutions of ../cat10_theory/relaxed_module.py (C triangular, Jordan blocks at stages (6,7), (8,9)): every step must hold up to the place
    where C diagonal is used, and that step must fail;  (b) Zhang's (11,17) method, where both data have dim F_1..F_4 = 0,1,2,3;
(c) Stepanov's (10,15) method, where only the reflected datum has."""
import sys, itertools
sys.path[:0] = ['../checks', '../cat10_theory']
import mpmath as mp
from lib import *
import relaxed_module as rm

class D:
    """A strictly lower, C lower triangular (lists of lists), eta, b; A eta = C eta, b A = b(I-C)."""
    def __init__(S, K, A, C, eta, b):
        S.K, S.A, S.C, S.eta, S.b, S.s = K, A, C, eta, b, len(A); z = K.iszero
        assert all(z(K.red(p-q)) for p, q in zip(S.mul(A, eta), S.mul(C, eta))) and all(z(K.red(p-q+r)) for p, q, r in zip(S.lmul(b, A), b, S.lmul(b, C)))
        assert all(z(A[i][j]) for i in range(S.s) for j in range(i, S.s)) and all(z(C[i][j]) for i in range(S.s) for j in range(i+1, S.s)) and not z(b[-1])
    def mul(S, M, v): return [S.K.red(sum((p*q for p, q in zip(r, v)), S.K.conv(0))) for r in M]
    def lmul(S, u, M): return [S.K.red(sum((u[i]*M[i][j] for i in range(S.s)), S.K.conv(0))) for j in range(S.s)]
    def dot(S, u, v): return S.K.red(sum((p*q for p, q in zip(u, v)), S.K.conv(0)))
    def refl(S):
        n, K = S.s, S.K; f = lambda M, e: [[K.red((e if i == j else 0) + (-1 if e else 1)*M[n-1-j][n-1-i]) for j in range(n)] for i in range(n)]
        return D(K, f(S.A, 0), f(S.C, 1), S.b[::-1], S.eta[::-1])
    def spaces(S, n):
        K, s, z = S.K, S.s, S.K.conv(0); cur = [S.eta + [K.conv(1)] + [z]*n]; S.S = [cur]
        for k in range(n):
            new = list(cur)
            for r in cur:
                v, f = r[:s], r[s:]
                new += [S.mul(S.A, v) + [z] + [K.red(f[i]*K.conv(Fraction(1, i+1))) for i in range(n)], S.mul(S.C, v) + [z] + f[:n]]
            cur = basis(K, new); S.S.append(cur)
        S.f = [len(elim(K, B, [range(s, s+n+1), range(s)])[1]) for B in S.S]
    def vanish(S, k, m):                                       # elements of S_k that vanish on the first m stages
        return elim(S.K, S.S[k], [range(m), range(m, len(S.S[k][0]))])[1]

def pint(K, p): return K.red(sum((q*K.conv(Fraction(1, i+1)) for i, q in enumerate(p)), K.conv(0)))
def pmul(K, p, q):
    r = [K.conv(0)]*(len(p)+len(q)-1)
    for i, u in enumerate(p):
        for j, w in enumerate(q): r[i+j] = K.red(r[i+j] + u*w)
    return r
def J(K, p): return [K.conv(0)] + [K.red(q*K.conv(Fraction(1, i+1))) for i, q in enumerate(p)]

def opening(S):
    """x in E_3 vanishing on stages 1..5, polynomial scaled to (theta^2)' = 4t^3 - 6ct^2 + 2c^2 t"""
    K, s = S.K, S.s; S.spaces(5); assert S.f[1:6] == [0, 1, 2, 3, 5]
    c = S.C[4][4]; assert K.iszero(K.red(c - S.C[3][3])) and not K.iszero(c)
    B = S.vanish(3, 5); assert len(B) == 1; q = K.red(4*K.inv(B[0][s+3])); x = [K.red(q*u) for u in B[0]]
    g = [K.conv(0), K.red(2*c*c), K.red(-6*c), K.conv(4)]; assert all(K.iszero(K.red(p-q)) for p, q in zip(x[s:], g + [K.conv(0)]*2))
    return c, x[:s], g

def both(name, S, p):
    K, s, z = S.K, S.s, S.K.iszero; Sr = S.refl(); c, x, g = opening(S); cr, y, _ = opening(Sr); v = [K.red(-u) for u in y[::-1]]; cc = K.red(1-cr)
    # weight of v: (sigma^2)', sigma = (1-t)(t-c'); in u = 1-t it is minus the derivative of u^2(u-cr)^2
    sg = pmul(K, [K.conv(1), K.conv(-1)], [K.red(-cc), K.conv(1)]); s2 = pmul(K, sg, sg); om = [K.red(i*s2[i]) for i in range(1, 5)]
    big = 0; cnt = 0
    for l in range(0, p-1-6+1):                                # all words w with 3 + |w| + 3 <= p-1
        for w in itertools.product('AC', repeat=l):
            u, q = x, g
            for ch in reversed(w): u, q = (S.mul(S.A, u), J(K, q)) if ch == 'A' else (S.mul(S.C, u), [K.conv(0)] + q)
            e = K.red(S.dot(v, u) - pint(K, pmul(K, om, q))); assert z(e), (w, e); big = max(big, K.size(e)); cnt += 1
    assert not S.vanish(4, s-6) and not Sr.vanish(4, s-6)      # (2) and its reflection
    print(f'{name}: dims 0,1,2,3,5 twice; x, v have the stated polynomials; {cnt} pairings v w x exact (max error {mp.nstr(mp.mpf(big), 3)}); (2) holds on both sides')
    return c, cc, x, v, s2, g

def relaxed():
    out = []
    mp.mp.dps = 60; m = mp.mpf; K = MP('1e-28')
    for c0, a0 in (('0.868610764154697', '0.525299819984192'), ('0.282286948518092', '3.56894479243441')):
        c0, a0 = m(c0), m(a0); Ph, Ps = rm.spaces(c0, a0); y0 = -rm.I(rm.pmul(rm.refl(Ph), rm.J(Ps)))/rm.I(rm.pmul(rm.refl(Ph), rm.J(Ph)))
        c, a, y = mp.findroot(rm.eqs, (c0, a0, y0), tol=1e-90, maxsteps=50); A, C, one, b, w = rm.build(c, a, y); assert w < 1e-50
        # the relaxed module is built in coordinates with b = e_14; clean entries that are 0 up to rounding
        re = lambda q: mp.re(q) if abs(q) > 1e-45 else m(0)
        L = lambda M: [[re(M[i, j]) for j in range(14)] for i in range(14)]
        S = D(K, L(A), L(C), [re(one[i]) for i in range(14)], [re(b[i]) for i in range(14)])
        c, cc, x, v, s2, g = both('relaxed', S, 10); A, C = S.A, S.C
        a, a7, b8, b9 = [C[i][i] for i in (5, 6, 7, 8)]
        assert abs(x[5]) > 1e-12 and abs(v[8]) > 1e-12 and abs(A[6][5]) > 1e-12 and abs(A[8][7]) > 1e-12; print('   Step 3: x_6, v_9, a_76, a_98 nonzero; c_7-c_6 =', mp.nstr(a7-a, 3), ' c_9-c_8 =', mp.nstr(b9-b8, 3))
        assert abs(a7-a) < 1e-40 and abs(b9-b8) < 1e-40
        X = [p - a*q for p, q in zip(S.mul(C, x), x)]; V = [p - b9*q for p, q in zip(S.lmul(v, C), v)]
        print('   diagonal C would give ((C-a)x)_7 = 0 and (v(C-b))_8 = 0; here they are C_76 x_6 =', mp.nstr(X[6], 6), 'and v_9 C_98 =', mp.nstr(V[7], 6)); assert abs(X[6]) > 1e-12 and abs(V[7]) > 1e-12
        th2 = pmul(K, [0, 0, m(1)], pmul(K, [-c, 1], [-c, 1])); N = pint(K, pmul(K, s2, th2)); E = pint(K, pmul(K, s2, J(K, th2)))
        e = S.dot(v, S.mul(A, S.mul(A, S.mul(A, x)))) + E; assert abs(e) < 1e-28
        print('   v A^3 x = -E with E =', mp.nstr(E, 8), '> 0, N =', mp.nstr(N, 8), '; (b-a) - 2E/N =', mp.nstr(b9-a-2*E/N, 8), '(0 in PROOF.md, Case 1)'); assert E > 0 and abs(b9-a-2*E/N) > 1e-6
        out.append((c, cc, x, v, A, C))
    return out

def tab(K, A, b):
    T = Tab(K, A, b); z = K.conv(0); s = T.s; AA = [[T.A[i][j] if j < i else z for j in range(s)] for i in range(s)]
    return D(K, AA, [[T.c[i] if i == j else z for j in range(s)] for i in range(s)], [K.conv(1)]*s, T.L)

if __name__ == '__main__':
    relaxed()
    mp.mp.dps = 49; K = MP(mp.mpf(10)**(-21)); both('Zhang (11,17)', tab(K, *load('../../search/solutions/s17_p11_zhang_rkresearch.txt', 17)), 11)
    P, A, b = stepanov_mod('../../data/stepanov15_order10.txt'); K = Mod(P); S = tab(K, A, b); z = K.iszero
    S.spaces(5); R = S.refl(); c, x, g = opening(R); assert S.f[1:6] == [0, 1, 2, 4, 6]
    print('Stepanov (10,15) reflected: x has the stated polynomial; x_6 != 0:', not z(x[5]), '; a_76 = 0:', z(R.A[6][5]), '; c_6 = c_7:', z(K.red(R.C[5][5]-R.C[6][6])),
          '; dim{E_4, zero on 1..7} =', len(R.vanish(4, 7)), '; dim{E_4 of the method, zero on 1..7} =', len(S.vanish(4, 7)))
    print('OK')
