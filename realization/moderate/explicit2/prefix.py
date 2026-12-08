# Contains material from D. K. Zhang's RKResearch (Apache License 2.0), modified here; see THIRD_PARTY.md.
"""A family of prefixes that contains Zhang's 20 stages (NOTES.md, Section 7). Seed: Stepanov, order 10, with its endpoint; q spans U(6).
 f17: order 7, node p1, zero on Jq, (t-p1)q.          f18: order 8, node p2, zero on Jq, J^2 q, J(tq), (t-p2)(t-p1)q.
 C = f19: order 9, node p3, zero on V = {J^2 q, J^3 q, J^2(tq), J((t-p2)(t-p1)q), (t-p3)Jq, (t-p3)J(tq), (t-p3)(t-p2)(t-p1)q}.
U(9) of the seed has dimension 7, so C exists if det(V) = 0: one equation for p1, p2, p3. Zhang: 1/2, (1-1/sqrt 3)/2, (1+1/sqrt 3)/2.
For given marks v, b, c (order 10) and W (order 9): u in P_9 is killed by E_0, E_1, I_1, I_v, I_b, I_c, E_v, E_b, E_W, and C(u) = 0 is needed.
python3 prefix.py : checks and the size of the family near Zhang's prefix"""
from second import *
import numpy as np

def legmat(n):
    """L[k][j]: coefficient of the orthonormal shifted Legendre polynomial j in t^k (degrees < n)"""
    P = [[mpf(1)], [mpf(-1), mpf(2)]]
    for k in range(1, n): P.append(padd([c * (2 * k + 1) / (k + 1) for c in pmul(P[k], [mpf(-1), mpf(2)])], P[k - 1], -mpf(k) / (k + 1)))
    return np.array([[float(mp.sqrt(2 * j + 1) * mp.fsum(c / (k + i + 1) for i, c in enumerate(P[j]))) for j in range(n)] for k in range(n)])
LM = legmat(10); Q0 = seedU(10, 6)[0]; Q0 = [c / max(map(abs, Q0)) for c in Q0]

def V_of(p1, p2, p3):
    q = Q0; Jq = J(q); tq = [mpf(0)] + q; b = tx(tx(q, p1), p2); return [J(Jq), J(J(Jq)), J(J(tq)), J(b), tx(Jq, p3), tx(J(tq), p3), tx(b, p3)]

class Fast:
    """the same in double precision, in the orthonormal basis; V is linear in p3"""
    def __init__(s):
        f = lambda u: np.array([float(c) for c in u] + [0.0] * (10 - len(u))); q = Q0; s.f = f; s.q = f(q); s.gauge = np.eye(10)[:3] @ LM; s.sh = lambda u: np.concatenate([[0], u[:-1]]); s.J = lambda u: np.concatenate([[0], u[:-1] / np.arange(1, 10)]); s.Jq = s.J(s.q); s.tq = s.sh(s.q); s.Jtq = s.J(s.tq)
    def M(s, p1, p2, p3):
        a = s.tq - p1 * s.q; b = s.sh(a) - p2 * a; V = np.array([s.J(s.Jq), s.J(s.J(s.Jq)), s.J(s.Jtq), s.J(b), s.sh(s.Jq) - p3 * s.Jq, s.sh(s.Jtq) - p3 * s.Jtq, s.sh(b) - p3 * b]) @ LM; V /= np.linalg.norm(V, axis=1)[:, None]; return np.vstack([s.gauge, V])
    def p3s(s, p1, p2):
        """real p3 with det = 0 (a cubic polynomial after removing the normalization)"""
        a = s.tq - p1 * s.q; b = s.sh(a) - p2 * a; V = lambda p3: np.vstack([s.gauge, np.array([s.J(s.Jq), s.J(s.J(s.Jq)), s.J(s.Jtq), s.J(b), s.sh(s.Jq) - p3 * s.Jq, s.sh(s.Jtq) - p3 * s.Jtq, s.sh(b) - p3 * b]) @ LM * 100])
        x = np.array([-1.0, 0.0, 1.0, 2.0]); y = np.array([np.linalg.det(V(t)) for t in x]); c = np.linalg.solve(np.vander(x, 4), y); c = c / np.abs(c).max(); c = c[np.argmax(np.abs(c) > 1e-9):]; return [r.real for r in np.roots(c) if abs(r.imag) < 1e-7]
    def C(s, p1, p2, p3): U, S, Vt = np.linalg.svd(s.M(p1, p2, p3)); return Vt[-1], S[-1], S[-2]
    def u(s, v, b, c, W):
        mono = lambda g: np.array(g); E = lambda x: np.array([x ** k for k in range(10)]); I = lambda x: np.array([x ** (k + 1) / (k + 1) for k in range(10)]); F = np.array([E(0.0), E(1.0), I(1.0), I(v), I(b), I(c), E(v), E(b), E(W)]); G = np.linalg.solve(LM, np.eye(10)); Fo = F @ G.T; Fo /= np.linalg.norm(Fo, axis=1)[:, None]; return np.linalg.svd(Fo)[2][-1]

if __name__ == '__main__':
    z3 = mp.sqrt(3); Z = (mpf(1) / 2, (1 - 1 / z3) / 2, (1 + 1 / z3) / 2); F = Fast(); V = V_of(*Z); R, pv = rref([u + [mpf(0)] * (10 - len(u)) for u in V]); print("rank of V at Zhang's nodes:", len(pv), "(high precision)")
    R, pv = rref([u + [mpf(0)] * (10 - len(u)) for u in V_of(mpf('.31'), mpf('.77'), mpf('.12'))]); print("rank of V at random nodes:", len(pv)); zf = [float(x) for x in Z]; print("p3 for Zhang's p1, p2:", F.p3s(zf[0], zf[1]), "expected", zf[2]); c, s1, s2 = F.C(*zf); ev = np.array([zf[1] ** k + zf[2] ** k + 32 / 27 * .5 ** k for k in range(10)]); print("smallest singular values %.1e %.1e" % (s1, s2))
    rng = np.random.default_rng(0)
    for k in range(8): p = rng.uniform(0, 1, 2); print("p1, p2", p.round(4), "p3", [round(x, 5) for x in F.p3s(*p)])
