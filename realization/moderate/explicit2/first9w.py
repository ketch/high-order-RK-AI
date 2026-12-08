# Contains material from D. K. Zhang's RKResearch (Apache License 2.0), modified here; see THIRD_PARTY.md.
"""First part with 26 stages, dense order 10, marks 1, v, b, c of order 10 and W of order 9 (divided by a), K = 9.
Prefix of 20 stages: Zhang's (see build20.py). U(8) has dimension 2. Then
  F1 = I_b - h1 E_W - h2 E_v - h3 I_v (order 9): zero on J q1, J q2 and, with its node s1, on (t-s1) q1, (t-s1) q2: a quadratic equation;
  F2 = I_v - k1 E_W (order 9): k1 and the node s2 from the last element of U(8);
  E_W (order 9), E_v, E_b, E_c (order 10). c, v, b, W must satisfy the relation of search49.py.
python3 first9w.py nconfig seed : test with random configurations"""
from build20 import *

def prefix9():
    A, b = stepanov(); S = Sys(A, b, 10, True); n = 22; h = mpf(1) / 2; u = (1 - 1 / mp.sqrt(3)) / 2; z = 1 - u; k = mpf(16) / 27
    S.stage(h, 7, E_(h, n)); S.stage(u, 8, lin((1, E_(u, n)), (k, E_(h, n)))); S.stage(z, 9, lin((1, E_(u, n)), (1, E_(z, n)), (2 * k, E_(h, n)))); S.stage(mpf(1) / 3, 8, E_(mpf(1) / 3, n)); return S

def refine_W(v, b, c, W):
    g = [mpf(0), mpf(0), mpf(1)]
    for z in (1, 1, v, v, b, b, c): g = pmul(g, [-mpf(z), mpf(1)])
    u0 = (1 - 1 / mp.sqrt(3)) / 2; val = lambda p, t: mp.polyval(p[::-1], t); C = lambda p: val(p, u0) + val(p, 1 - u0) + mpf(32) / 27 * val(p, mpf(1) / 2); der = lambda p: [k * p[k] for k in range(1, len(p))]
    ze = C(der([mpf(0)] + g)) / C(der(g)); u = der(pmul(g, [-ze, mpf(1)])); return mp.findroot(lambda t: val(u, t), mpf(W), tol=mpf(10) ** (-mp.mp.dps + 10))

def first9w(v, b, c, W, root=0, swap=False, verbose=True):
    """returns None if the quadratic equation has no real root"""
    if swap: v, b = b, v
    S = prefix9(); n = 22; I = lambda x: I_(x, n); E = lambda x: E_(x, n); js = range(5, 11); q = S.U(8); assert len(q) == 2; rest = [E(W), E(v), I(v)]
    M = [[app(f, J(p)) for f in rest] for p in q]; x0, free = solve(M, [app(I(b), J(p)) for p in q]); nl = null(M, 3); assert len(nl) == 1
    F = lambda x: lin((1, I(b)), *[(-y, f) for y, f in zip(x, rest)]); A0 = F(x0); B0 = lin(*[(-y, f) for y, f in zip(nl[0], rest)]); t = lambda f, p: app(f, [mpf(0)] + p)
    a2 = t(B0, q[0]) * app(B0, q[1]) - t(B0, q[1]) * app(B0, q[0]); a0 = t(A0, q[0]) * app(A0, q[1]) - t(A0, q[1]) * app(A0, q[0]); a1 = t(A0, q[0]) * app(B0, q[1]) + t(B0, q[0]) * app(A0, q[1]) - t(A0, q[1]) * app(B0, q[0]) - t(B0, q[1]) * app(A0, q[0]); D = a1 ** 2 - 4 * a0 * a2
    if D < 0: return None
    th = (-a1 + (1 if root == 0 else -1) * mp.sqrt(D)) / (2 * a2); F1 = lin((1, A0), (th, B0)); p = max(q, key=lambda p: abs(app(F1, p))); s1 = t(F1, p) / app(F1, p)
    if min(abs(s1 - x) for x in S.c) < TOL(): print('  root', root, 'swap', swap, ': s1 =', mp.nstr(s1, 8), 'is a node in use'); return None
    S.stage(s1, 9, F1); r = S.U(8); assert len(r) == 1; r = r[0]
    F2 = lin((1, I(v)), (-app(I(v), J(r)) / app(E(W), J(r)), E(W))); s2 = t(F2, r) / app(F2, r); S.stage(s2, 9, F2); assert not S.U(8); S.stage(W, 9, E(W)); sW = S.n - 1; st = {}
    for x in (v, b, c): S.stage(x, 10, E(x)); st[x] = S.n - 1
    m = max(abs(y) for r in S.A for y in r); assert not S.U(9)
    if verbose: print("  first part: s1 %s s2 %s" % (mp.nstr(s1, 8), mp.nstr(s2, 8)), dims(S, js), "stages", S.n, "max|a| %s" % mp.nstr(m, 4))
    if swap: v, b = b, v
    return S, [(mpf(1), 15), (v, st[v]), (b, st[b]), (c, st[c])], sW, m

if __name__ == '__main__':
    from search49 import config, lobatto
    mp.mp.dps = 120; rng = np.random.default_rng(int(sys.argv[2])); lob = lobatto(11); done = False
    for k in range(int(sys.argv[1])):
        a, mk, ix = config(rng, lob); v, b, c, W = map(mpf, mk); W = refine_W(v, b, c, W); print("config", ix, "a %.5f" % a, "v,b,c,W", mk.round(5).tolist())
        for sw, rt in ((False, 0), (False, 1), (True, 0), (True, 1)):
            R = first9w(v, b, c, W, rt, sw)
            if R is None: print("  swap", sw, "root", rt, ": not possible"); continue
            if not done: test_first(R[0], 9, R[1]); done = True
