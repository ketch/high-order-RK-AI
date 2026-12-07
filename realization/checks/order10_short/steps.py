"""Every statement of PROOF.md, Steps 1-3 (and Section 8 of short_proofs.tex, Steps 1-4), evaluated on
  (a) the 14-stage tableaux and data over finite fields (construct.py), where all of them must hold,
  (b) the relaxed solutions of cat10_theory/NOTES.md, Section 8 (C triangular), where the steps that use diagonal C at stages 6..9 must fail,
  (c) Zhang's (11,17) and Stepanov's (10,15) methods.
Field classes and elimination come from ../order9/own.py, method readers from ../lib.py; the word spaces are built here from the definitions, with a full matrix C.   Run: python3 -B steps.py"""
import sys, glob, re, itertools
sys.path[:0] = ['../order9', '..', '../../cat10_theory']
from own import Fp, MPF, ech, rk, ker, dot, Fr, mp
import lib
class D:
    def __init__(S, K, A, C, eta, b, p):
        S.K, S.A, S.C, S.eta, S.b, S.p, S.s, S.o = K, A, C, eta, b, p, len(b), K.el(0); S.n = p + 3
        S.At, S.Ct = [list(x) for x in zip(*A)], [list(x) for x in zip(*C)]; e = [K.el(1)] + [S.o]*(S.n - 1)
        S.S = S.spaces([eta + e], lambda y: S.two(y, S.A, S.J)+S.two(y, S.C, S.t), 5); S.T = S.spaces([b + e], lambda y: S.two(y, S.At, S.Js)+S.two(y, S.Ct, S.t), 5)
    def two(S, y, M, op): return [S.mv(M, y[:S.s]) + op(y[S.s:])]
    def mv(S, M, x): return [sum((a*b for a, b in zip(r, x)), S.o) for r in M]
    def J(S, f): assert S.K.zero(f[-1]); return [S.o] + [x*S.K.el(Fr(1, i + 1)) for i, x in enumerate(f[:-1])]
    def Js(S, f): h = S.J(f); return [sum(h, S.o)] + [-x for x in h[1:]]
    def t(S, f): assert S.K.zero(f[-1]); return [S.o] + f[:-1]
    def spaces(S, cur, nxt, k):
        out = [cur]
        for _ in range(k): cur = ech(S.K, cur + [z for y in cur for z in nxt(y)])[0]; out.append(cur)
        return out
    def zero_first(S, L):
        """rank of first components, and the elements (0,P)"""
        B, _, rest = ech(S.K, L, S.s); return len(B), [r for r in rest if any(not S.K.zero(x) for x in r)]
    def zero_second(S, L): # defects: eliminate the polynomial part
        _, _, rest = ech(S.K, [y[S.s:] + y[:S.s] for y in L], S.n); return ech(S.K, [r[S.n:] for r in rest])[0] if rest else []
    def vanish(S, L, st):
        """elements of span L that vanish on the stages st (1-based)"""
        st = [i - 1 for i in st]; kk = ker(S.K, [[y[i] for y in L] for i in st], len(L)); return [[sum((a*y[j] for a, y in zip(k, L)), S.o) for j in range(len(L[0]))] for k in kk]
    def I(S, f, g): return sum((x*y*S.K.el(Fr(1, i + j + 1)) for i, x in enumerate(f) if S.K.size(x) for j, y in enumerate(g) if S.K.size(y)), S.o)
def pm(K, *fs):
    h = [K.el(1)]
    for f in fs: h = [sum((h[i]*f[k-i] for i in range(len(h)) if 0 <= k - i < len(f)), K.el(0)) for k in range(len(h) + len(f) - 1)]
    return h
def prop(K, u, w): n = max(len(u), len(w)); u, w = [list(x) + [K.el(0)]*(n - len(x)) for x in (u, w)]; return rk(K, [u]) == 1 and rk(K, [w]) == 1 and rk(K, [u, w]) == 1
def study(name, X, full, relaxed=False):
    K, s, z = X.K, X.s, X.K.zero; nz = lambda x: not z(x); p = X.p
    dE = [X.zero_first(L) for L in X.S]; dT = [X.zero_first(L) for L in X.T]; F = [X.zero_second(L) for L in X.S]; G = [X.zero_second(L) for L in X.T]
    h = [u - v + w for u, v, w in zip(X.mv(X.At, X.b), X.b, X.mv(X.Ct, X.b))]
    print(f'{name}: p={p}, s={s}, dim E_0..5 = {[x[0] for x in dE]}, F_1..5 = {[len(f) for f in F[1:]]}, T_0..5 = {[x[0] for x in dT]}, F\'_1..5 = {[len(f) for f in G[1:]]}, h = 0: {all(map(z, h))}')
    assert all(not x[1] for x in dE) and all(not x[1] for x in dT[:5]); fl = [len(f) for f in F[1:]] == [0, 1, 2, 3, 5]; gl = [len(f) for f in G[1:]] == [0, 1, 2, 3, 5]
    assert all(map(z, h)) and nz(X.b[-1]) and all(z(dot(v[:s], f)) for k in range(6) for v in X.T[k] for f in (F[p-1-k] if p-1-k <= 5 else F[5]))
    if full: assert fl and gl and dE[3][0] == dT[3][0] == 6
    c = lambda i: X.C[i-1][i-1]; l = lambda q: s + 1 - q; e = K.el(1); res = {}
    def side(L3, L4, dd):
        Q = L3 and X.vanish(L3, range(1, 6)); assert len(Q) == 1; return Q[0]
    if fl:                                                       # opening, x, reflected (2)
        x = X.vanish(X.S[3], range(1, 6)); assert len(x) == 1; x = x[0]; cc = c(5); assert z(c(4) - cc) and nz(cc); th = [K.el(0), -cc, e]
        tt = pm(K, th, th); gg = [i*a for i, a in enumerate(tt)][1:]; assert prop(K, x[s:], gg); lam = x[s+3]/gg[3]; x = [a/lam for a in x]
        assert not X.vanish(X.T[4], range(7, s + 1)), '(2)'; assert nz(x[5]); print('   c_4 = c_5 != 0; x has polynomial (th^2)\'; (2): no row of T_4 on stages 1..6; x_6 != 0; c_6 = c_7:', z(c(6) - c(7)), '; a_76 = 0:', z(X.A[6][5]))
    if gl:
        v = X.vanish(X.T[3], range(s - 4, s + 1)); assert len(v) == 1; v = v[0]; d = c(l(5)); assert z(c(l(4)) - d) and nz(d - 1); si = [-d, 1 + d, -e]
        ss = pm(K, si, si); om = [i*a for i, a in enumerate(ss)][1:]; assert prop(K, v[s:], om); lam = v[s+3]/om[3]; v = [a/lam for a in v]; vl = s - 5
        assert not X.vanish(X.S[4], range(1, s - 5)), '(2) reflected'; assert nz(v[vl-1]); print(f"   reflected: c_{l(5)} = c_{l(4)} != 1; v has weight (si^2)'; no column of E_4 on the last six stages; v_{vl} != 0; c_{vl} = c_{vl-1}:", z(c(vl) - c(vl-1)), f'; a_{vl},{vl-1} = 0:', z(X.A[vl-1][vl-2]))
    if not (fl and gl): return
    n = 0; todo = [(x[:s], gg)]
    for L in range(p - 6):                                       # |w| <= p-7: 3+|w|+3 <= p-1
        for y, P in todo: assert z(dot(v[:s], y) - X.I(om, P)); n += 1
        todo = [w for y, P in todo for w in ((X.mv(X.A, y), [K.el(0)] + [a*K.el(Fr(1, i + 1)) for i, a in enumerate(P)]), (X.mv(X.C, y), [K.el(0)] + P))]
    print(f'   {n} pairings v w x = <om w^g>: OK')
    if s != 14: return
    xx, vv = x[:s], v[:s]; A, C, At, Ct = X.A, X.C, X.At, X.Ct; mv = X.mv; pad = lambda f: f + [K.el(0)]*(X.n - len(f)); sh = lambda y, k, q: [a - k*b for a, b in zip(y, q)]
    Ax, vA = mv(A, xx), mv(At, vv); Jx = X.J(pad(gg)); Jv = X.Js(pad(om))
    assert len(X.vanish(X.S[4], range(1, 8))) <= 1 and len(X.vanish(X.T[4], range(8, 15))) == 1
    V0 = X.vanish(X.T[4], range(8, 15))[0][:s]; assert nz(V0[6]); com = [a - b for a, b in zip(mv(C, Ax), mv(A, mv(C, xx)))]
    assert z(dot(V0, com)) and z(dot(V0, mv(A, Ax))); N, E = X.I(ss, tt), X.I(ss, X.J(pad(tt))); path = vv[8]*A[8][7]*A[7][6]*A[6][5]*xx[5]
    assert z(dot(vv, mv(A, mv(A, Ax))) - path) and z(path + E); print('   V_0 on stages 1..7 unique, (V_0)_7 != 0, V_0(CA-AC)x = V_0 A^2 x = 0; v A^3 x = single path = -E; E = 0:', z(E))
    eqL, eqR = z(c(6) - c(7)), z(c(8) - c(9)); L0, R0 = z(A[6][5]), z(A[8][7]); assert eqL != L0 and eqR != R0; print(f'   Claim: exactly one alternative on each side: ({"P" if eqL else "Z"}), ({"P" if eqR else "Z"}\')')
    a_, b_ = c(6), c(8); XX, gX = (sh(mv(C, xx), a_, xx), sh(X.t(pad(gg)), a_, pad(gg))) if eqL else (Ax, Jx); VV, oV = (sh(mv(Ct, vv), b_, vv), sh(X.t(pad(om)), b_, pad(om))) if eqR else (vA, Jv)
    good = all(map(z, XX[:7])) and all(map(z, VV[7:]))
    if relaxed: assert not good and nz(XX[6]) and nz(VV[7]) and z(XX[6] - C[6][5]*xx[5]) and z(VV[7] - vv[8]*C[8][7]) and nz((b_ - a_)*N - 2*E); print('   C not diagonal: X_7 = C_76 x_6 != 0 and V_8 = v_9 C_98 != 0, relation (5) fails, as expected'); return
    assert good; V2 = sh(mv(Ct, VV), a_, VV); X2 = sh(mv(C, XX), b_, XX)
    th_, si_ = th, si; ta, tb = [-a_, e], [-b_, e]; q3 = [[K.el(i == j) for j in range(3)] for i in range(3)]
    if eqL: assert all(map(z, V2[5:])) and all(z(X.I(pm(K, ta, oV), pm(K, th_, f))) for f in q3)
    if eqR: assert all(map(z, X2[:9])) and all(z(X.I(pm(K, tb, gX), pm(K, si_, f))) for f in q3)
    assert z(dot(VV, mv(A, Ax))) and z(dot(vA, mv(A, XX))); print('   supports of X, V; (3) and its reflection where they apply; (4): OK')
    if eqL and eqR: assert z((b_ - a_)*N - 2*E) and nz(N); print("   (5) holds;  c = 1+c':", z(cc - 1 - d))
    if L0 and R0: assert z(N) and z(E) and z(X.I(pm(K, [K.el(0), e], ss), tt)); print('   N = <t si^2 th^2> = E = 0')
if __name__ == '__main__':
    files = sorted(glob.glob('tableau_F*.txt') + glob.glob('datum_F*.txt')); assert len(files) == 7
    for fn in files:
        K = Fp(int(re.search(r'F(\d+)_', fn)[1])); A = [[K.el(0)]*14 for _ in range(14)]; Y = {k: [None]*14 for k in ('b', 'c', 'eta')}
        for w in map(str.split, open(fn)):
            if w[0] == 'a': A[int(w[1])-1][int(w[2])-1] = K.el(int(w[3]))
            elif w[0] in Y: Y[w[0]][int(w[1])-1] = K.el(int(w[2]))
        C = [[Y['c'][i] if i == j else K.el(0) for j in range(14)] for i in range(14)]; study(fn, D(K, A, C, Y['eta'], Y['b'], 10), True)
        R = lambda M: [[M[13-j][13-i] for j in range(14)] for i in range(14)]
        study('   reflection', D(K, R(A), [[(K.el(1) if i == j else K.el(0)) - C[13-j][13-i] for j in range(14)] for i in range(14)], Y['b'][::-1], Y['eta'][::-1], 10), True)
    import relaxed_module as rm
    mp.mp.dps = 60
    for c0, a0 in (('0.868610764154697', '0.525299819984192'), ('0.282286948518092', '3.56894479243441')):
        c0, a0 = mp.mpf(c0), mp.mpf(a0); Ph, Ps = rm.spaces(c0, a0); y0 = -rm.I(rm.pmul(rm.refl(Ph), rm.J(Ps)))/rm.I(rm.pmul(rm.refl(Ph), rm.J(Ph)))
        c, a, y = mp.findroot(rm.eqs, (c0, a0, y0), tol=1e-90, maxsteps=50); A, C, one, b, w = rm.build(c, a, y); assert rm.check(A, C, one, b)[1] < 1e-50
        f = lambda M: [[mp.re(M[i, j]) for j in range(M.cols)] for i in range(M.rows)]; K = MPF('1e-28'); study('relaxed, c = ' + mp.nstr(mp.re(c), 8), D(K, f(A), f(C), [r[0] for r in f(one)], f(b)[0], 10), True, relaxed=True)
        print('     pivots: smallest accepted', mp.nstr(K.lo, 3), ', largest rejected', mp.nstr(K.hi, 3))
    R = '../../../'; mp.mp.dps = 49; K = MPF('1e-20'); A, b = lib.load(R + 'search/solutions/s17_p11_zhang_rkresearch.txt', 17)
    dg = lambda K, A: [[sum(r, K.el(0)) if i == j else K.el(0) for j in range(len(A))] for i, r in enumerate(A)]; cv = lambda K, A: [[K.el(x) for x in r] for r in A]
    A = cv(K, A); study('Zhang (11,17)', D(K, A, dg(K, A), [K.el(1)]*17, [K.el(x) for x in b], 11), False); print('     pivots: smallest accepted', mp.nstr(K.lo, 3), ', largest rejected', mp.nstr(K.hi, 3))
    P, A, b = lib.stepanov_mod(R + 'data/stepanov15_order10.txt'); K = Fp(P); A = cv(K, A); study('Stepanov (10,15)', D(K, A, dg(K, A), [K.el(1)]*15, [K.el(x) for x in b], 10), False)
    print('OK')
