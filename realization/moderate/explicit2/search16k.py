"""Order 16 with 33 stages, K = 7, e = 6, w = 3, with a generalized seed (NOTES.md, Section 6).
nu(f) = kappa * integral over [0,1] of (1-s)^(kappa-1) f(s) ds, nu(t^k) = k!/((kappa+1)...(kappa+k)); kappa = 0: f(1).
Seed of order 6: A(j) = span(E_0, nu P_{6-j}). Marks 0, m1, m2, m3: 0 and three interior nodes of the 9-point Lobatto rule; w of order 7.
Branch 0: T = psi p1 J, H = psi p0; x1 does not matter. Unknowns d, w, x2, x3, x4, kappa; 6 equations.
Branch 1: T = psi p0, H = psi p1 J; x1 is an unknown; 7 equations.   python3 search16k.py branch nstarts seed out.jsonl"""
from red7b import *
from search16 import lobatto
from itertools import combinations
E = 6; NP = 8
def mono():
    """values of t^k in the orthonormal basis: phi_j = sum_k MT[j,k] t^k, degrees < NP+1"""
    x = np.linspace(0, R, 40); V = np.vander(x, NP + 1, increasing=True); return np.linalg.lstsq(V, basis(x)[:NP + 1].T, rcond=None)[0].T.copy()
MT = np.ascontiguousarray(mono()); EV0 = np.ascontiguousarray(Ev(0.0))

@numba.njit(cache=False)
def nuP(kap, i):
    """the functional nu(t^i .) in the orthonormal basis"""
    m = np.empty(NP + 1 + i); m[0] = 1.0
    for k in range(1, len(m)): m[k] = m[k - 1] * k / (kap + k)
    out = np.zeros(NB); out[:NP + 1] = MT @ m[i:]; return out

@numba.njit(cache=False)
def kern(F, j):
    """basis (rows) of the polynomials of degree <= j killed by the rows of F"""
    V = np.linalg.svd(F[:, :j + 1].copy())[2]; k = len(F); out = np.zeros((j + 1 - k, NB)); out[:, :j + 1] = V[k:]; return out

@numba.njit(cache=False)
def resk(v, m, br):
    d, w, kap = v[0], v[1], v[2]; xs = np.empty(4); xs[1:] = v[3:6]; xs[0] = v[6] if br else 0.37; y = GY / d; W = GW / d * (1 - d * y) * (1 - d * y - w)
    for k in range(3): W = W * (1 - d * y - m[k])
    BY = np.empty((NB, len(y)))
    for k in range(len(y)): BY[:, k] = bas(y[k])
    BY[E + 2:] = 0; psi = np.empty((5, NB)); psi[4] = nz(BY @ W)
    for k in range(3, -1, -1): W = W * (y - xs[k]); psi[k] = nz(BY @ W)
    F = np.empty((4, NB)); F[0] = EV0
    for i in range(3): F[i + 1] = nuP(kap, i)
    q = kern(F, 4)[0]; p = np.argmax(np.abs(q)); q = q * np.sign(q[p]); U0 = kern(F[:2], 6); P0 = psi[0].copy(); P1 = nz(JJ.T @ psi[1]); P0[E + 1:] = 0; P1[E + 1:] = 0; T = P1 if br == 0 else nz(P0); Jq = nz(JJ @ q); JJq = nz(JJ @ Jq); r = np.empty(6 + br)
    r[0] = T @ Jq; r[1] = T @ JJq; r[2] = T @ nz(JJ @ (TT @ q)); i = 3
    if br: r[3] = P1 @ JJq; i = 4
    L = hcut(hcut(hcut(U0, P1), P0), psi[1]); P2 = nz(JJ.T @ psi[2]); P3 = nz(JJ.T @ psi[3]); c = L @ P2
    G = L @ L.T                                                                     # L is orthonormal; its basis may jump, so use invariant combinations for the step control only
    r[i] = c[0]; r[i + 1] = c[1]; L = hcut(L, psi[2]); r[i + 2] = L[0] @ P3; return r

def solve_one(v, m, br, lo, hi):
    from scipy.optimize import least_squares
    return least_squares(resk, v, args=(m, br), bounds=(lo, hi), x_scale=1.0, max_nfev=300, xtol=1e-15, ftol=1e-15, gtol=1e-15)

if __name__ == '__main__':
    br, ns, seed = map(int, sys.argv[1:4]); out = sys.argv[4]; rng = np.random.default_rng(seed); lob = lobatto(9); C = list(combinations(range(7), 3)); n = 6 + br; lo = np.full(n, -6.0); hi = np.full(n, 6.0); lo[0] = .15; hi[0] = 1.4; lo[1] = -.6; hi[1] = 1.6; lo[2] = -.97; hi[2] = 12
    print("branch", br, "unknowns = equations =", n, flush=True); best = []; k = bad = 0; why = {}; t0 = time.time()
    for t in range(ns):
        ix = C[rng.integers(len(C))]; m = lob[list(ix)]; v = np.concatenate([[rng.uniform(.3, 1.25), rng.uniform(.02, 1.0), rng.choice([rng.uniform(-.8, .8), rng.uniform(0, 5)])], rng.uniform(-.1, 1.6, 3 + br)]); S = solve_one(v, m, br, lo, hi); f = np.abs(S.fun).max(); best.append(f)
        if f < 1e-12:
            v = S.x; x = v[3:6 + br]; N = np.concatenate([[0, 1], x]); M = np.concatenate([[0, v[1]], m]); D = min(abs(N[i] - N[j]) for i in range(len(N)) for j in range(i)); DW = min(abs(v[1] - y) for y in np.concatenate([[0], m])); Z = min(abs(1 - v[0] * a - b) for a in N[1:] for b in M); s = np.linalg.svd(S.jac)[1]
            key = 'equal nodes' if D < 1e-6 else 'w on a mark' if DW < 1e-5 else 'node on a mark' if Z < 1e-6 else 'kappa at a bound' if v[2] < -.96 or v[2] > 11.9 else ''
            if key: bad += 1; why[key] = why.get(key, 0) + 1; continue
            k += 1; print("sol %.0e smallest sv %.0e dist %.4f w-marks %.4f nodes-marks %.4f" % (f, s[-1], D, DW, Z), "marks", ix, "d,w,kappa", v[:3].round(5).tolist(), "x2,x3,x4" + (",x1" if br else ""), x.round(5).tolist(), flush=True)
            open(out, 'a').write(json.dumps(dict(br=br, ix=[int(i) for i in ix], v=v.tolist(), f=f, sv=s[-1])) + '\n')
        if (t + 1) % 250 == 0: print(t + 1, "starts, solutions", k, "not admissible", bad, why, "best", ' '.join('%.0e' % x for x in np.sort(best)[:6]), "%.0fs" % (time.time() - t0), flush=True)
    print("done", ns, "solutions", k, "not admissible", bad, why)
