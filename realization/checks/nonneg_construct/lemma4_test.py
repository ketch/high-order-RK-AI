"""Tests of Lemma 4 (the proof is in CHECK.md).
(a) exact: with forced orders only, number of (T) equations at p = 5..8; every tree reduces to an irreducible one by the rule, with gamma(t) = gamma(t') prod gamma(sigma).
(b) numerical (double precision SVD): at the certified points the gradients of ALL order conditions up to p, with respect to all entries of the
    pattern, lie in the row space of the gradients of (S), (T).
(c) control: leave out one equation, move along the new direction, solve the others again: order p is lost.
usage: python3 lemma4_test.py"""
import numpy as np, rk
from rk import BY, size, dens, N, Point
from certify_own import setup
m = lambda p, l: max(1, (p - 1 - l) // 2)
for p in (5, 6, 7, 8):
    def red(t, l):
        """reduce the subtrees of a vertex at depth l; returns the new tree and the product of gamma(sigma)"""
        out = []; g = 1
        for u in t:
            if 2 <= size(u) <= m(p, l): out += [()] * size(u); g *= dens(u)
            else: v, h = red(u, l + 1); out.append(v); g *= h
        return tuple(sorted(out, key=lambda u: (size(u), str(u)))), g
    irr = set(); tot = 0
    for n in range(1, p + 1):
        for t in BY[n]:
            v, g = red(t, 0); assert size(v) == n and dens(v) * g == dens(t); assert red(v, 0) == (v, 1); irr.add(v); tot += 1
    print('p', p, 'trees', tot, '(T) with forced orders', len(irr))
M = '../../nonneg/construct/'
def grads(s, x, E, W):
    P = Point(s, {k: v / N for k, v in x.items()}, 1.0); return np.array([np.subtract(*P.dfg(e, W)) for e in E]), np.array([P.fg(e)[0] - P.fg(e)[1] for e in E])
def rank(A): v = np.linalg.svd(A, compute_uv=False); return int((v > 1e-11 * v[0]).sum()), v
for p, nm in ((6, 's10'), (7, 's14'), (8, 's20')):
    s, L, q, free, x, E, nT, V = setup(f'{M}methods/{nm}_p{p}_certified.txt', f'{M}data/{nm}_p{p}_start.jsonl', p)
    W = sorted([('a', i, j) for i in range(2, s+1) for j in range(1, i) if j == 1 or L[j] <= L[i] + 1] + [('b', i) for i in range(1, s+1) if i == 1 or L[i] == 0])
    T = [(0, t) for n in range(1, p + 1) for t in BY[n]] + [(i, t) for i in range(2, s+1) for n in range(2, q[i]+1) for t in BY[n]]
    J = grads(s, x, E, W)[0]; K = grads(s, x, T, W)[0]; Q = np.linalg.qr(J.T)[0]
    off = np.abs(K - (K @ Q) @ Q.T).max(); r, sv = rank(J)
    Q1 = np.linalg.qr(np.delete(J, nT - 1, 0).T)[0]; off1 = np.abs(K - (K @ Q1) @ Q1.T).max()
    print(f'p {p}: pattern entries {len(W)}, equations {len(E)} of rank {r} (singular values {sv[0]:.1e} .. {sv[-1]:.1e}); all {len(T)} conditions: largest part outside the row space {off:.1e}; with the last (T) equation left out {off1:.1e}')
    assert r == len(E) and off < 1e-9 and off1 > 1e-6
    # (c) float Newton for the remaining equations
    worst = []
    for k in range(len(E)):
        E1 = E[:k] + E[k+1:]; y = {v: x.get(v, 0) for v in x}; JV = grads(s, y, E1, V)[0]; nul = np.linalg.svd(JV)[2][-1]
        z = {a: v / N for a, v in y.items()}; st = 1e-4 * min(1, 1 / np.abs(nul).max())
        for a, d in zip(V, nul): z[a] += st * d
        for _ in range(8):
            P = Point(s, z, 1.0); G = np.array([P.fg(e)[0] - P.fg(e)[1] for e in E1]); JJ = np.array([np.subtract(*P.dfg(e, V)) for e in E1]); dx = np.linalg.lstsq(JJ, G, rcond=None)[0]
            for a, d in zip(V, dx): z[a] -= d
        P = Point(s, z, 1.0); rest = max(abs(P.fg(e)[0] - P.fg(e)[1]) for e in E1); out = max(abs(P.fg(e)[0] - P.fg(e)[1]) for e in T[:sum(len(BY[n]) for n in range(1, p+1))])
        worst.append((rest, out))
    good = [(r, o) for r, o in worst if r < 1e-12]
    print(f'   leaving out one equation: {len(good)} of {len(E)} runs converged; largest violated order condition is between {min(o for r, o in good):.1e} and {max(o for r, o in good):.1e}')
