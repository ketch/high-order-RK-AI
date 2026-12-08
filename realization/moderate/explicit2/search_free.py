"""Search for solutions of the second-part equations (w = 4) with free marks. The equations and the Levenberg-Marquardt iteration are
those of ../explicit/red7b.py (imported; copy of that file here), with any number fm of free marks.
python3 search_free.py e K I fm branch nstarts seed out.jsonl
The marks are 0, a and a*mk (fm of them); I = K + 2 - (2 + fm) if all marks have order K+1."""
from red7b import *
if __name__ == '__main__':
    e, K, I, fm, br, ns, seed = map(int, sys.argv[1:8]); out = sys.argv[8]; assert I == K - fm and I >= 4; rng = np.random.default_rng(seed); q, U0 = setup(e); n = 11 + I + fm; lo = np.full(n, -8.0); hi = np.full(n, 8.0); lo[:2] = .1; hi[:2] = 1.2
    print("e", e, "K", K, "p", K + e + 3, "I", I, "free marks", fm, "unknowns", n, "equations", 13 + br, flush=True); t0 = time.time(); best = []; k = bad = onmark = 0; mk = np.zeros(fm)
    for t in range(ns):
        v = np.concatenate([rng.uniform(.25, .95, 2), rng.uniform(-.1, 1.6, I), rng.uniform(-.3, 1.6, 5), rng.normal(size=4), np.sort(rng.uniform(.1, .95, fm))])
        try: v, f = lm(v, lo, hi, e, q, U0, mk, br, I, fm, 300)
        except (np.linalg.LinAlgError, ZeroDivisionError): continue
        best.append(f)
        if f < 1e-12:
            N = np.concatenate([[0, 1], v[2:7 + I]]); M = np.concatenate([[0, 1], v[11 + I:]]); D = min(abs(N[i] - N[j]) for i in range(len(N)) for j in range(i)); DM = min(abs(M[i] - M[j]) for i in range(len(M)) for j in range(i))
            Z = min(abs(1 - v[1] * x - v[0] * m) for x in N[1:] for m in np.concatenate([[0, 1], v[11 + I:]]))      # (H3): no node may lie on a mark
            if D < 1e-6 or DM < 1e-3 or Z < 1e-6: bad += 1; onmark += D >= 1e-6 and Z < 1e-6; continue
            k += 1; print("sol %.0e dist %.4f marks dist %.4f to marks %.4f" % (f, D, DM, Z), "marks/a", v[11 + I:].round(4).tolist(), "a,d", v[:2].round(4).tolist(), "chain", v[2:2 + I].round(4).tolist(), "s", v[2 + I:7 + I].round(4).tolist(), flush=True)
            open(out, 'a').write(json.dumps(dict(e=e, K=K, I=I, mk=v[11 + I:].tolist(), v=v[:11 + I].tolist(), br=br, f=f, dist=D)) + '\n')
        if (t + 1) % 500 == 0: print(t + 1, "starts, solutions", k, "not admissible", bad, "(node on a mark: %d)" % onmark, "best", ' '.join('%.0e' % x for x in np.sort(best)[:6]), "%.0fs" % (time.time() - t0), flush=True)
    print("done", ns, "solutions", k, "not admissible", bad, "node on a mark", onmark)
