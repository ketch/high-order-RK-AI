"""Order 20 with 49 stages (K = 9, e = 8, I = 5): search for the second part (NOTES.md, Section 7).
Marks of order 10: 0, a, a v, a b, a c; one mark a W of order 9 only. E_{t=1} must be <pi_5 r .> on P_9 with r in P_5, which forces a, av, ab, ac
to be interior nodes of the 11-point Lobatto rule on [0,1]. First part (26 stages): I_c must be available at order 9 after v, b, W; so W is a
zero of u, where J u = t^2 (t-1)^2 (t-v)^2 (t-b)^2 (t-c)(t-zeta) and zeta follows from C(u) = 0, C = E_u + E_z + (32/27) E_{1/2}.
Unknowns d, x1..x5, s1..s5, h, zeta', c0, c1 (15); the 13 equations of red7b.py, branch 0.   python3 search49.py nstarts seed out.jsonl"""
from red7b import *
from search16 import lobatto
from numpy.polynomial import polynomial as Po

@numba.njit(cache=False)
def lma(v, lo, hi, e, q, U0, mk, I, itmax):
    """lm of red7b.py with v[0] = a fixed"""
    lam = 1e-2; r = res(v, e, q, U0, mk, 0, I, 0); f = (r * r).sum(); n = len(v); Jm = np.zeros((len(r), n))
    for it in range(itmax):
        for k in range(1, n): dv = 1e-7 * max(1.0, abs(v[k])); w = v.copy(); w[k] += dv; Jm[:, k] = (res(w, e, q, U0, mk, 0, I, 0) - r) / dv
        if not np.isfinite(Jm).all(): return v, 1e9
        A = Jm @ Jm.T; ok = False
        for _ in range(12):
            B = A.copy()
            for k in range(len(r)): B[k, k] += lam * f ** 0.5 + 1e-18
            st = -Jm.T @ np.linalg.solve(B, r); a = np.max(np.abs(st))
            if a > 0.5: st *= 0.5 / a
            w = np.minimum(np.maximum(v + st, lo), hi); rw = res(w, e, q, U0, mk, 0, I, 0); fw = (rw * rw).sum()
            if fw < f: ok = True; break
            lam = lam * 6 + 1e-12
        if not ok: break
        good = fw < 0.3 * f; v = w; r = rw
        if good: lam *= 0.1
        elif fw < 0.9 * f: lam *= 0.5
        f = fw
        if f < 1e-27: break
        if it == 120 and f > 1e-6: break
    return v, f ** 0.5

def w_candidates(v, b, c):
    """real W with their zeta; all nodes divided by a"""
    g = np.array([0, 0, 1.0])
    for z in (1, 1, v, v, b, b, c): g = Po.polymul(g, [-z, 1.0])
    u0 = (1 - 3 ** -.5) / 2; C = lambda p: Po.polyval(u0, p) + Po.polyval(1 - u0, p) + 32 / 27 * Po.polyval(.5, p); d0 = Po.polyder(Po.polymul(g, [0, 1.0])); d1 = Po.polyder(g); zeta = C(d0) / C(d1); u = Po.polyder(Po.polymul(g, [-zeta, 1.0])); R = Po.polyroots(u)
    return zeta, [x.real for x in R if abs(x.imag) < 1e-9 and min(abs(x - y) for y in (0, 1, v, b, c)) > 1e-4]

def config(rng, lob):
    """a random choice: four Lobatto nodes, roles, W. Returns a, (v, b, c, W) divided by a"""
    while True:
        ix = rng.permutation(9)[:4]; a, v, b, c = lob[ix]; v, b, c = v / a, b / a, c / a; z, W = w_candidates(v, b, c); W = [x for x in W if -.5 < a * x < 1.5]
        if W: return a, np.array([v, b, c, W[rng.integers(len(W))]]), [int(i) for i in ix]

if __name__ == '__main__':
    ns, seed = int(sys.argv[1]), int(sys.argv[2]); out = sys.argv[3]; rng = np.random.default_rng(seed); e, K, I = 8, 9, 5; q, U0 = setup(e); lob = lobatto(11); assert len(lob) == 9; n = 11 + I; lo = np.full(n, -8.0); hi = np.full(n, 8.0); lo[1] = .1; hi[1] = 1.3; best = []; k = bad = 0; why = {}; t0 = time.time()
    print("order 20, 49 stages; unknowns", n - 1, "equations 13; Lobatto nodes", lob.round(5).tolist(), flush=True)
    for t in range(ns):
        a, mk, ix = config(rng, lob); v = np.concatenate([[a, rng.uniform(.25, 1.2)], rng.uniform(-.1, 1.6, I), rng.uniform(-.3, 1.6, 5), rng.normal(size=4)])
        try: v, f = lma(v, lo, hi, e, q, U0, mk, I, 300)
        except (np.linalg.LinAlgError, ZeroDivisionError): continue
        best.append(f)
        if f < 1e-12:
            N = np.concatenate([[0, 1], v[2:7 + I]]); M = np.concatenate([[0, 1], mk]) * a; D, p = min((abs(N[i] - N[j]), (j, i)) for i in range(len(N)) for j in range(i)); Z = min(abs(1 - v[1] * x - y) for x in N[1:] for y in M)
            key = 'nodes %s' % (p,) if D < 1e-6 else 'node on a mark' if Z < 1e-6 else ''
            if key: bad += 1; why[key] = why.get(key, 0) + 1; continue
            k += 1; print("sol %.0e dist %.4f nodes-marks %.4f" % (f, D, Z), "lobatto", ix, "marks", M.round(4).tolist(), "d %.5f" % v[1], "chain", v[2:2 + I].round(4).tolist(), "s", v[2 + I:7 + I].round(4).tolist(), flush=True)
            open(out, 'a').write(json.dumps(dict(e=e, K=K, I=I, br=0, ix=ix, mk=mk.tolist(), v=v.tolist(), f=f, dist=D)) + '\n')
        if (t + 1) % 500 == 0: print(t + 1, "starts, solutions", k, "not admissible", bad, why, "best", ' '.join('%.0e' % x for x in np.sort(best)[:6]), "%.0fs" % (time.time() - t0), flush=True)
    print("done", ns, "solutions", k, "not admissible", bad, why)
