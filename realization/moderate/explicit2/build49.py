# Contains material from D. K. Zhang's RKResearch (Apache License 2.0), modified here; see THIRD_PARTY.md.
"""Order 20 with 49 stages: python3 build49.py cand49.jsonl line seeds8.jsonl line out.txt
Refines the candidate (a and the marks are known numbers), builds and tests both parts alone, then joins by linear algebra (joinlin.py)."""
from first9w import *
from refine import report
import gmpy2
from gmpy2 import mpfr
from joinlin import join_linear

def lobatto_hp(n, approx):
    """interior node of the n-point Lobatto rule on [0,1] next to approx"""
    f = lambda t: mp.diff(lambda x: mp.legendre(n - 1, x), t)
    P = [[mpf(1)], [mpf(0), mpf(1)]]
    for k in range(1, n - 1): P.append(padd([c * (2 * k + 1) / (k + 1) for c in [mpf(0)] + P[k]], P[k - 1], -mpf(k) / (k + 1)))
    d = [k * P[n - 1][k] for k in range(1, n)]; r = mp.findroot(lambda t: mp.polyval(d[::-1], t), mpf(2 * approx - 1), tol=mpf(10) ** (-mp.mp.dps + 10)); return (r + 1) / 2

if __name__ == '__main__':
    mp.mp.dps = 140; gmpy2.get_context().precision = 466; c = json.loads(open(sys.argv[1]).read().splitlines()[int(sys.argv[2]) - 1]); e, K, I, br = c['e'], c['K'], c['I'], c['br']; assert (e, K, I, br) == (8, 9, 5, 0); a0 = c['v'][0]
    L = [lobatto_hp(11, a0 * x) for x in [1] + c['mk'][:3]]; assert max(abs(x - a0 * y) for x, y in zip(L, [1] + c['mk'][:3])) < 1e-10; a = L[0]; v_, b_, c_ = [x / a for x in L[1:]]; W = refine_W(v_, b_, c_, c['mk'][3]); assert abs(W - c['mk'][3]) < 1e-9; mk = [v_, b_, c_, W]
    q = seedU(SEED[e], e - 3)[0]; U0 = seedU(SEED[e], e); line = dict(c); line['K'] = 0; v, _ = start(line, e, I, br, q, marks=mk); v[0] = a; fun = lambda u: residual(u, e, I, mk, br, q, U0); v = newton(fun, v, fixed=(0,)); r, P, T1, T2, T3, s6 = residual(v, e, I, mk, br, q, U0, True); P.br = br; report(P, s6)
    B = [x for x in (first9w(v_, b_, c_, W, rt, sw) for sw in (False, True) for rt in (0, 1)) if x]; assert B, "no first part"; S1, marks, sW, m = min(B, key=lambda x: x[3]); print(" first part with max|a|", mp.nstr(m, 4)); test_first(S1, K, marks)
    L = json.loads(open(sys.argv[3]).read().splitlines()[int(sys.argv[4]) - 1]); assert L['Q'] == 8; seed = hp_refine(np.array(L['v']), L['s'], L['Q'], [], verbose=True); S2, rho = build_second(P, T1, T2, T3, s6, seed, e); test_second(S2, P, rho, e); print(" rho", [mp.nstr(x, 4) for x in rho]); print(" nodes 1 - d tau", [mp.nstr(1 - P.d * x, 6) for x in S2.c], flush=True)
    g = lambda x: mpfr(mp.nstr(x, 139)); n2 = S2.n; A1 = np.array([[g(a * x) for x in r] for r in S1.A], object); A2 = np.array([[g(P.d * S2.A[n2 - 1 - j][n2 - 1 - i]) for j in range(n2)] for i in range(n2)], object); X2 = np.array([g(1 - P.d * x) for x in S2.c[::-1]], object); b2 = np.array([g(x) for x in S2.z[::-1]], object)
    R = join_linear(A1, A2, X2, b2, 20, 9, M=30)
    if R is None: print(" joining: no solution"); sys.exit(1)
    A, b, info = R; Am = [[mpf(str(x)) for x in r] for r in A]; bm = [mpf(str(x)) for x in b]; print(" joined: %d stages, max|a| %s max|b| %s" % (len(bm), mp.nstr(max(abs(x) for r in Am for x in r), 4), mp.nstr(max(map(abs, bm)), 4)))
    write(sys.argv[5], Am, bm, ["explicit Runge-Kutta method, %d stages, constructed for classical order 20; numerical, 80 digits" % len(bm), "layout: a i j value, b i value (1-based)",
          "first part: 26 stages; its first 20 are D. K. Zhang's (dzhang314/RKResearch), seed: Stepanov, order 10, 15 stages (doi:10.5281/zenodo.15429897)", "second part: linearized correction after M. Moenius, doi:10.5281/zenodo.24887326", "candidate %s line %s" % (sys.argv[1].split('/')[-1], sys.argv[2])])
