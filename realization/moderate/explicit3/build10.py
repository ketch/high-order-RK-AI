"""Methods with K = 10 (first part: 30 stages, dense order 11, first10.py): refine a candidate of red7b.py, build both parts, test them, join them (Theorem E).
python3 build10.py candidates.jsonl line FIRST.json METHOD12 SEEDS out.txt [which4]     SEEDS as in build9.py"""
from build9 import *
from first10 import build_first10
from refine import report
if __name__ == '__main__':
    mp.mp.dps = 115; f, ln, fj, meth, sds, out = sys.argv[1:7]; c = json.loads(open(f).read().splitlines()[int(ln)-1]); e, K, I, br = c['e'], c['K'], c['I'], c['br']; assert K == 10
    D = json.load(open(fj)); mk = [mpf(x) for x in D['marks'][:4]]; assert max(abs(x-mpf(y)) for x, y in zip(mk, c['mk'])) < 1e-9, "candidate belongs to other marks"
    q = seedU(SEED[e], e-3)[0]; U0 = seedU(SEED[e], e); v, _ = start(c, e, I, br, q, marks=mk); v = newton(lambda u: residual(u, e, I, mk, br, q, U0), v); r, P, T1, T2, T3, s6 = residual(v, e, I, mk, br, q, U0, True); P.br = br; report(P, s6)
    S1, marks = build_first10(D, meth); B1 = test_first(S1, K, marks); sd = sds.split(':')
    if e < 10: L = json.loads(open(sd[0]).read().splitlines()[int(sd[1])-1]); assert L['Q'] == SEED[e]; seed = hp_refine(np.array(L['v']), L['s'], L['Q'], [], verbose=True)
    else: seed = seed12(sd[0], None, int(sd[2]), float(sd[3]), P.x+P.s+[s6]+[(1-m)/P.d for m in P.marks])
    print(" seed nodes", [mp.nstr(mp.fsum(r), 6) for r in seed[0]], "weights", [mp.nstr(x, 5) for x in seed[1]])
    S2, rho = build_second(P, T1, T2, T3, s6, seed, e); B2 = test_second(S2, P, rho, e); print(" rho", [mp.nstr(x, 4) for x in rho]); A, b = join(S1, P.a, marks, B1, K, S2, rho, B2, P, e)
    write(out, A, b, ["explicit Runge-Kutta method, %d stages, constructed for classical order %d; numerical, 80 digits" % (len(b), K+e+3), "layout: a i j value, b i value (1-based)",
          "first part: dense order 11 with 30 stages (first10.py), seed: 19-stage method of order 12 (%s)" % meth.split('/')[-1], "second part: linearized correction after M. Moenius, doi:10.5281/zenodo.24887326; structure suggested by D. K. Zhang's methods (dzhang314/RKResearch)", "candidate %s line %s, first part %s, seed %s" % (f.split('/')[-1], ln, fj.split('/')[-1], sds.split('/')[-1])])
