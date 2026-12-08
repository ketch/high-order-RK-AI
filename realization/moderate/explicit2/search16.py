"""Order 16 with 33 stages, K = 7, e = 6: search for the second part in double precision (NOTES.md, Section 6).
Marks 0, m1, m2, m3 (order 8) and w (order 7); chain of 4. The evaluation at the reversed origin must be <pi_4 r .> on P_7 with r in P_4;
this forces m1, m2, m3 to be interior nodes of the 9-point Lobatto rule on [0,1].
Second part: seed of order 4 (5 stages with the endpoint), S (order 4), T, H (order 5), F (order 5, free), T2 = psi p1 J, T3 = psi p0 (order 6), chain.
U(5) after H: E0 = J^2 q, E1 = (t-s3)Jq, E2 = (t-s2)(t-s1)q + h Jq. F leaves Q1 = E0 + g1 E2, Q2 = E1 + g2 E2.
Unknowns d, w, x1..x4, s1, s2, s3, h, g1, g2, s5 (13); equations: T2 on J Qk, (t-s5)Qk (4), chain 3+2+1.
python3 search16.py nstarts seed out.jsonl"""
from red7b import *
from itertools import combinations
from numpy.polynomial import legendre as LL

@numba.njit(cache=False)
def res16(v, q, U0, m):
    e = 6; I = 4; d = v[0]; w = v[1]; xs = v[2:6]; s1, s2, s3, h, g1, g2, s5 = v[6], v[7], v[8], v[9], v[10], v[11], v[12]; y = GY / d; W = GW / d * (1 - d * y) * (1 - d * y - w)
    for k in range(3): W = W * (1 - d * y - m[k])
    BY = np.empty((NB, len(y)))
    for k in range(len(y)): BY[:, k] = bas(y[k])
    BY[e + 2:] = 0; psi = np.empty((I + 1, NB)); psi[I] = nz(BY @ W)
    for k in range(I - 1, -1, -1): W = W * (y - xs[k]); psi[k] = nz(BY @ W)
    P0 = psi[0].copy(); P1 = nz(JJ.T @ psi[1]); P0[e + 1:] = 0; P1[e + 1:] = 0; Jq = nz(JJ @ q); b = TT @ q - s1 * q; E0 = nz(JJ @ Jq); E1 = nz(TT @ Jq - s3 * Jq); E2 = nz(TT @ b - s2 * b + h * Jq)
    r = np.empty(10); Q1 = nz(E0 + g1 * E2); Q2 = nz(E1 + g2 * E2); r[0] = P1 @ (JJ @ Q1); r[1] = P1 @ (TT @ Q1 - s5 * Q1); r[2] = P1 @ (JJ @ Q2); r[3] = P1 @ (TT @ Q2 - s5 * Q2)
    L = hcut(hcut(hcut(U0, P1), P0), psi[1]); P2 = nz(JJ.T @ psi[2]); P3 = nz(JJ.T @ psi[3]); P4 = nz(JJ.T @ psi[4])
    for k in range(3): r[4 + k] = L[k] @ P2
    L = hcut(L, psi[2]); r[7] = L[0] @ P3; r[8] = L[1] @ P3; L = hcut(L, psi[3]); r[9] = L[0] @ P4; return r

@numba.njit(cache=False)
def lm16(v, lo, hi, q, U0, m, itmax):
    lam = 1e-2; r = res16(v, q, U0, m); f = (r * r).sum(); n = len(v); Jm = np.empty((len(r), n))
    for it in range(itmax):
        for k in range(n): dv = 1e-7 * max(1.0, abs(v[k])); w = v.copy(); w[k] += dv; Jm[:, k] = (res16(w, q, U0, m) - r) / dv
        if not np.isfinite(Jm).all(): return v, 1e9
        A = Jm @ Jm.T; ok = False
        for _ in range(12):
            B = A.copy()
            for k in range(len(r)): B[k, k] += lam * f ** 0.5 + 1e-18
            st = -Jm.T @ np.linalg.solve(B, r); a = np.max(np.abs(st))
            if a > 0.5: st *= 0.5 / a
            w = np.minimum(np.maximum(v + st, lo), hi); rw = res16(w, q, U0, m); fw = (rw * rw).sum()
            if fw < f: ok = True; break
            lam = lam * 6 + 1e-12
        if not ok: break
        good = fw < 0.3 * f; v = w; r = rw
        if good: lam *= 0.1
        elif fw < 0.9 * f: lam *= 0.5
        f = fw
        if f < 1e-27: break
    return v, f ** 0.5

def lobatto(n):
    """interior nodes of the n-point Lobatto rule on [0,1]"""
    c = np.zeros(n); c[n - 1] = 1; z = LL.legroots(LL.legder(c)); assert np.abs(np.imag(z)).max() < 1e-14; return np.sort((np.real(z) + 1) / 2)

if __name__ == '__main__':
    ns, seed = int(sys.argv[1]), int(sys.argv[2]); out = sys.argv[3]; rng = np.random.default_rng(seed); Us = seedU(4, 7); q = Us[3][0].copy(); U0 = np.array(Us[6]); assert len(Us[3]) == 1 and len(U0) == 6; lob = lobatto(9); assert len(lob) == 7
    C = list(combinations(range(7), 3)); n = 13; lo = np.full(n, -8.0); hi = np.full(n, 8.0); lo[0] = .15; hi[0] = 1.3; lo[1] = -.5; hi[1] = 1.5; t0 = time.time(); best = []; k = bad = 0; why = {}
    print("order 16, 33 stages; Lobatto nodes", lob.round(5).tolist(), flush=True)
    for t in range(ns):
        ix = C[rng.integers(len(C))]; m = lob[list(ix)]; v = np.concatenate([[rng.uniform(.3, 1.2), rng.uniform(.02, 1.0)], rng.uniform(-.1, 1.6, 4), rng.uniform(-.3, 1.4, 3), rng.normal(size=3), [rng.uniform(-.3, 1.5)]])
        try: v, f = lm16(v, lo, hi, q, U0, m, 300)
        except (np.linalg.LinAlgError, ZeroDivisionError): continue
        best.append(f)
        if f < 1e-12:
            N = np.concatenate([[0, 1], v[2:9], v[12:]]); M = np.concatenate([[0, v[1]], m]); D, a = min((abs(N[i] - N[j]), (j, i)) for i in range(len(N)) for j in range(i)); DM = min(abs(v[1] - x) for x in np.concatenate([[0], m])); Z = min(abs(1 - v[0] * x - y) for x in N[1:] for y in M)
            if D < 1e-6 or DM < 1e-5 or Z < 1e-6: bad += 1; key = ('nodes', a) if D < 1e-6 else 'w on a mark' if DM < 1e-5 else 'node on a mark'; why[key] = why.get(key, 0) + 1; continue
            k += 1; print("sol %.0e dist %.4f w-marks %.4f nodes-marks %.4f" % (f, D, DM, Z), "marks", ix, "d,w", v[:2].round(4).tolist(), "chain", v[2:6].round(4).tolist(), "s1,s2,s3,h,g1,g2,s5", v[6:].round(4).tolist(), flush=True)
            open(out, 'a').write(json.dumps(dict(ix=[int(i) for i in ix], v=v.tolist(), f=f, dist=D, dw=DM, dm=Z)) + '\n')
        if (t + 1) % 500 == 0: print(t + 1, "starts, solutions", k, "not admissible", bad, why, "best", ' '.join('%.0e' % x for x in np.sort(best)[:6]), "%.0fs" % (time.time() - t0), flush=True)
    print("done", ns, "solutions", k, "not admissible", bad, why)
