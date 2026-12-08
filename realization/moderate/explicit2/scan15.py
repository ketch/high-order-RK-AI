"""Order 15, 30 stages: random choices of the free parameters (x1, the nodes s1 of both parts, the seed, the roles of the marks), smallest max|a| kept.
python3 scan15.py ntries seed out.txt"""
from build15 import *
import io, contextlib, random
if __name__ == '__main__':
    mp.mp.dps = 110; gmpy2.get_context().precision = 366; nt, sd = int(sys.argv[1]), int(sys.argv[2]); rn = random.Random(sd); C = [json.loads(l) for l in open('candidates/red3b_br0_1.jsonl')]; SD = [json.loads(l) for l in open('data/seed4_free.jsonl')]; q = seedU(4, 3)[0]; U0 = seedU(4, 5); LG = leg01(8); best = None; V = {}
    for t in range(nt):
        ln = rn.randrange(3); x1 = mpf(rn.randint(-5, 130)) / 100 + mpf('0.003'); ai = rn.randrange(3); sw = rn.random() < .5; sf = mpf(rn.randint(5, 95)) / 100 + mpf('0.002'); ss = mpf(rn.randint(5, 120)) / 100 + mpf('0.004'); sl = rn.randrange(len(SD)); log = io.StringIO()
        if ln not in V: V[ln] = newton(lambda u: res15(u, q, U0, LG), [mpf(x) for x in C[ln]['v']], fixed=(6,), verbose=False)
        v = list(V[ln]); v[6] = x1; P = Par15(v); a = P.m[ai]; X = [m / a for i, m in enumerate(P.m) if i != ai]; X = X[::-1] if sw else X; tag = "line %d x1 %s a %d swap %d s1 %s %s seed %d" % (ln + 1, mp.nstr(x1, 4), ai, sw, mp.nstr(sf, 4), mp.nstr(ss, 4), sl + 1)
        try:
            with contextlib.redirect_stdout(log):
                S1, marks, sw_ = first15(a, X[0], X[1], P.w / a, sf); S2, rho = second15(P, hp_refine(np.array(SD[sl]['v']), 4, 4, []), ss)
        except AssertionError as e: print(tag, "not possible:", e); continue
        except ValueError as e: print(tag, 'FAILED', e, '| near-equal quantities:', [mp.nstr(x, 12) for x in (ss, P.d)], log.getvalue()); raise
        g = lambda x: mpfr(mp.nstr(x, 109)); n2 = S2.n; A1 = np.array([[g(a * x) for x in r] for r in S1.A], object); A2 = np.array([[g(P.d * S2.A[n2 - 1 - j][n2 - 1 - i]) for j in range(n2)] for i in range(n2)], object); X2 = np.array([g(1 - P.d * x) for x in S2.c[::-1]], object); b2 = np.array([g(x) for x in S2.z[::-1]], object)
        with contextlib.redirect_stdout(log): R = join_linear(A1, A2, X2, b2, 15, 7, M=12, tol=mpfr(10) ** -40)
        if R is None: print(tag, "no solution", log.getvalue().splitlines()[-1]); continue
        A, b, _ = R; ma = max(abs(x) for x in A.ravel()); mb = max(abs(x) for x in b); print(tag, "max|a| %.3g max|b| %.3g" % (ma, mb), flush=True)
        if best is None or ma < best[0]: best = (ma, tag, A, b)
    ma, tag, A, b = best; print("best: %.4g" % ma, tag); write(sys.argv[3], [[mpf(str(x)) for x in r] for r in A], [mpf(str(x)) for x in b], ["explicit Runge-Kutta method, 30 stages, constructed for classical order 15; numerical, 80 digits", "layout: a i j value, b i value (1-based)",
          "first part: dense order 8 with 18 stages, seed: Cooper and Verner, order 8; second part after M. Moenius, doi:10.5281/zenodo.24887326", "structure suggested by D. K. Zhang's methods (dzhang314/RKResearch); candidate red3b_br0_1.jsonl, " + tag])
