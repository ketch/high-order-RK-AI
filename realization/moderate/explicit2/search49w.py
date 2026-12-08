"""Order 20 with 49 stages, extra mark W free: the four nonzero marks of order 10 are fixed at interior nodes of the 11-point Lobatto rule, chain
nodes x1..x6; W is given by 1 - d x6 (or 1 - d x5, the equations are symmetric in x5, x6). 16 unknowns, 13 equations (NOTES.md, Section 7).
python3 search49w.py nstarts seed out.jsonl"""
from search49 import *
if __name__ == '__main__':
    from itertools import combinations
    ns, seed = int(sys.argv[1]), int(sys.argv[2]); out = sys.argv[3]; rng = np.random.default_rng(seed); e, I = 8, 6; q, U0 = setup(e); lob = lobatto(11); C = list(combinations(range(9), 4)); n = 11 + I; lo = np.full(n, -8.0); hi = np.full(n, 8.0); lo[1] = .1; hi[1] = 1.3; best = []; k = bad = 0; why = {}; t0 = time.time()
    for t in range(ns):
        L = C[rng.integers(len(C))]; m = lob[list(L)]; a = m[3]; mk = m[:3] / a; v = np.concatenate([[a, rng.uniform(.25, 1.2)], rng.uniform(-.1, 1.6, I), rng.uniform(-.3, 1.6, 5), rng.normal(size=4)])
        try: v, f = lma(v, lo, hi, e, q, U0, mk, I, 300)
        except (np.linalg.LinAlgError, ZeroDivisionError): continue
        best.append(f)
        if f < 1e-12:
            N = np.concatenate([[0, 1], v[2:7 + I]]); M = np.concatenate([[0], m]); D, p = min((abs(N[i] - N[j]), (j, i)) for i in range(len(N)) for j in range(i)); Z = min(abs(1 - v[1] * x - y) for x in N[1:] for y in M); key = 'nodes %s' % (p,) if D < 1e-6 else 'node on a mark' if Z < 1e-6 else ''
            if key: bad += 1; why[key] = why.get(key, 0) + 1; continue
            k += 1; w5, w6 = 1 - v[1] * v[6], 1 - v[1] * v[7]; print("sol %.0e dist %.4f nodes-marks %.4f" % (f, D, Z), "lobatto", L, "w5 %.5f w6 %.5f" % (w5, w6), "d %.5f" % v[1], "chain", v[2:2 + I].round(4).tolist(), "s", v[2 + I:7 + I].round(4).tolist(), flush=True)
            open(out, 'a').write(json.dumps(dict(L=[int(i) for i in L], w5=w5, w6=w6, mk=mk.tolist(), v=v.tolist(), f=f, dist=D)) + '\n')
        if (t + 1) % 1000 == 0: print(t + 1, "starts, solutions", k, "not admissible", bad, why, "best", ' '.join('%.0e' % x for x in np.sort(best)[:6]), "%.0fs" % (time.time() - t0), flush=True)
    print("done", ns, "solutions", k, "not admissible", bad, why)
