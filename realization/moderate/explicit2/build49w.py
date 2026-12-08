# Contains material from D. K. Zhang's RKResearch (Apache License 2.0), modified here; see THIRD_PARTY.md.
"""Order 20 with 49 stages, general prefix (NOTES.md, Section 7).
python3 build49w.py cand49w.jsonl line seeds8.jsonl line out.txt [p1 p2]
Marks of order 10: 0 and four interior Lobatto nodes; one mark w of order 9 with w = 1 - d x6 (or x5). First part, 26 stages: Stepanov's method and its
endpoint; f17, f18, C (prefix.py) with C(u) = 0; E_{1/3}; F1, F2, E_W, E_v, E_b, E_c (first9w.py)."""
import itertools
from first9w import *
import first9w as F9
from build49 import lobatto_hp, join_linear, gmpy2, mpfr, report
from prefix import V_of

def functional_C(v, b, c, W):
    """C on P_9: zero on J^i q-type vectors common to all prefixes and on u; gauge: zero on 1, t, t^2"""
    n = 10; q = seedU(10, 6)[0]; tq = [mpf(0)] + q; fixed = [J(q), J(tq), J(J(q)), J(J(J(q))), J(J(tq)), J([mpf(0)] + tq)]; N = null([E_(0, n), E_(1, n), I_(1, n), I_(v, n), I_(b, n), I_(c, n), E_(v, n), E_(b, n), E_(W, n)], n); assert len(N) == 1; u = N[0]
    pad = lambda p: list(p) + [mpf(0)] * (n - len(p)); M = [pad(p) for p in fixed + [u]] + [pad([mpf(1)]), pad([mpf(0), mpf(1)]), pad([mpf(0), mpf(0), mpf(1)])]; r = len(rref(M[:6])[1]); C = null(M, n); print("  rank of the fixed vectors", r, ", functionals C:", len(C)); assert len(C) == 1; return C[0] + [None] * 0, q

def prefix_general(C, q, p1, p2):
    S0 = stepanov(); S = Sys(S0[0], S0[1], 10, True); n = 22; Jq = J(q); a = tx(q, p1); b = tx(a, p2); t = [mpf(0)] + b; p3 = app(C, t) / app(C, b); th = mpf(1) / 3
    S.stage(p1, 7, functional([(Jq, 0), (a, 0), (q, 1)], 7)); S.stage(p2, 8, functional([(Jq, 0), (J(Jq), 0), (J([mpf(0)] + q), 0), (b, 0), (a, 1)], 8)); S.stage(p3, 9, C); S.stage(th, 8, E_(th, n)); return S, p3

if __name__ == '__main__':
    mp.mp.dps = 140; gmpy2.get_context().precision = 466; cd = json.loads(open(sys.argv[1]).read().splitlines()[int(sys.argv[2]) - 1]); o = sys.argv[6:]; p1, p2 = (mpf(o[0]), mpf(o[1])) if o else (mpf('0.45'), mpf('0.2')); e, K = 8, 9
    lob = [0.0]; import numpy.polynomial.legendre as LL; cc = np.zeros(11); cc[10] = 1; lob = np.sort((np.real(LL.legroots(LL.legder(cc))) + 1) / 2); Mh = [lobatto_hp(11, x) for x in lob[cd['L']]]; v0 = cd['v']; a = Mh[3]; assert abs(a - v0[0]) < 1e-12
    # refinement with I = 6 and the four marks fixed
    q8 = seedU(SEED[e], e - 3)[0]; U0 = seedU(SEED[e], e); line = dict(K=0, v=v0, mk=None); mk = [x / a for x in Mh[:3]]; v, _ = start(line, e, 6, 0, q8, marks=mk); v[0] = a; v = newton(lambda u: residual(u, e, 6, mk, 0, q8, U0), v, fixed=(0,))
    best = None
    for which in (6, 5):
        x = list(v[2:8]); x = x if which == 6 else x[:4] + [x[5], x[4]]; w = 1 - v[1] * x[5]; v5 = [a, v[1]] + x[:5] + list(v[8:]); print("extra mark w =", mp.nstr(w, 10), "from x%d" % which, flush=True)
        for ia, ic in itertools.permutations(range(4), 2):
            A_ = Mh[ia]; c = Mh[ic] / A_; b, vv = [Mh[i] / A_ for i in range(4) if i not in (ia, ic)]; W = w / A_
            try: C, q = functional_C(vv, b, c, W); F9.prefix9 = lambda: prefix_general(C, q, p1, p2)[0]
            except AssertionError as err: print("   roles", ia, ic, "C:", err); continue
            for sw, rt in itertools.product((False, True), (0, 1)):
                try: R = F9.first9w(vv, b, c, W, rt, sw, verbose=False)
                except (AssertionError, ValueError) as err: print("   roles", ia, ic, sw, rt, "not possible:", err); continue
                if R is None: continue
                m = R[3]; print("   roles a %d c %d swap %d root %d: max|a| %s" % (ia, ic, sw, rt, mp.nstr(m, 4)), flush=True)
                if best is None or m < best[0]: best = (m, R, ia, ic, vv, b, c, W, v5, w, which)
    assert best, "no first part"; m, (S1, marks, sW, _), ia, ic, vv, b, c, W, v5, w, which = best; a = Mh[ia]; print(" chosen: roles", ia, ic, "w from x%d" % which, "max|a|", mp.nstr(m, 4)); test_first(S1, K, marks)
    # second part with I = 5: marks 0, a, then the others and W, all divided by a. The equations depend on the set of the marks only
    v5[0] = a; mk5 = [vv, b, c, W]; line = dict(K=0, v=v5, mk=None); v5s, _ = start(line, e, 5, 0, q8, marks=mk5); r, P, T1, T2, T3, s6 = residual(v5s, e, 5, mk5, 0, q8, U0, True); P.br = 0; rm = max(map(abs, r)); print(' residual with I = 5:', mp.nstr(rm, 3)); assert rm < mpf(10) ** -100; report(P, s6)   # no Newton step: for a fixed W the Jacobian is singular (hidden relation)
    L = json.loads(open(sys.argv[3]).read().splitlines()[int(sys.argv[4]) - 1]); assert L['Q'] == 8; seed = hp_refine(np.array(L['v']), L['s'], L['Q'], [], verbose=True); S2, rho = build_second(P, T1, T2, T3, s6, seed, e); test_second(S2, P, rho, e); print(" rho", [mp.nstr(x, 4) for x in rho]); print(" nodes 1 - d tau", [mp.nstr(1 - P.d * x, 6) for x in S2.c], flush=True)
    g = lambda x: mpfr(mp.nstr(x, 139)); n2 = S2.n; A1 = np.array([[g(a * x) for x in r] for r in S1.A], object); A2 = np.array([[g(P.d * S2.A[n2 - 1 - j][n2 - 1 - i]) for j in range(n2)] for i in range(n2)], object); X2 = np.array([g(1 - P.d * x) for x in S2.c[::-1]], object); b2 = np.array([g(x) for x in S2.z[::-1]], object)
    R = join_linear(A1, A2, X2, b2, 20, 9, M=30)
    if R is None: print(" joining: no solution"); sys.exit(1)
    A, b, info = R; Am = [[mpf(str(x)) for x in r] for r in A]; bm = [mpf(str(x)) for x in b]; print(" joined: %d stages, max|a| %s max|b| %s" % (len(bm), mp.nstr(max(abs(x) for r in Am for x in r), 4), mp.nstr(max(map(abs, bm)), 4)))
    write(sys.argv[5], Am, bm, ["explicit Runge-Kutta method, %d stages, constructed for classical order 20; numerical, 80 digits" % len(bm), "layout: a i j value, b i value (1-based)",
          "first part: 26 stages, a variant of D. K. Zhang's (dzhang314/RKResearch, order 20 with 51 stages), seed: Stepanov, order 10, 15 stages (doi:10.5281/zenodo.15429897)", "second part: linearized correction after M. Moenius, doi:10.5281/zenodo.24887326", "candidate %s line %s" % (sys.argv[1].split('/')[-1], sys.argv[2])])
