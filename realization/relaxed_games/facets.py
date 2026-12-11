"""Facets of the convex hull of observed local vectors (conjectures [H] until proved).

usage: python3 facets.py out.txt file.npz [file.npz ...]
(1) states: for every sampled state and level j >= 2 with u_(j-1) > 0, the vector
      (u_(j-2), u_(j-1), u_j, v_(j-1), v_j, smax_j)   smax_j = u_j - Dmin_j = largest slack at level j over x in F_q^*
(2) transitions: for every move [L, H] and every level j, by the position of j (below L, L, inside, H, H+1, above),
      (u_(j-1), u_j, v_j, u'_(j-1), u'_j, v'_j)
(3) the slack at the node used: for every move and every level j in [L, H] with j >= 2 and u_(j-1) > 0,
      (u_(j-2), u_(j-1), u_j, v_(j-1), s_j)
Facets are computed with scipy's ConvexHull (Qhull) after removing duplicate points and restricting to the affine hull;
each facet is printed as an integer inequality a.x <= b (coefficients scaled to integers).
"""
import sys
from fractions import Fraction
import numpy as np
from scipy.spatial import ConvexHull
from analyze1 import split


def int_ineq(a, b):
    fr = [Fraction(float(v)).limit_denominator(60) for v in list(a) + [b]]
    den = np.lcm.reduce([f.denominator for f in fr])
    vals = [int(f * den) for f in fr]
    g = np.gcd.reduce([abs(v) for v in vals if v]) or 1
    return [v // g for v in vals]


def hull_facets(P, names):
    P = np.unique(np.asarray(P, float), axis=0)
    if len(P) < 2:
        return ['(fewer than 2 distinct points)']
    c = P.mean(axis=0)
    U, s, Vt = np.linalg.svd(P - c)
    r = int((s > 1e-9).sum())
    out = []
    if r < P.shape[1]:   # equalities: the affine hull
        for row in Vt[r:]:
            row = row / np.abs(row).max()
            e = int_ineq(row, row @ c)
            out.append('EQ  ' + ' + '.join('%d*%s' % (a, n) for a, n in zip(e[:-1], names) if a) + ' = %d' % e[-1])
    if r == 0:
        return out
    Q = (P - c) @ Vt[:r].T
    if r == 1:
        lo, hi = Q[:, 0].min(), Q[:, 0].max()
        for sgn, val in ((1, hi), (-1, -lo)):
            a = sgn * Vt[0]; b = sgn * (Vt[0] @ c) + val
            m = np.abs(a).max(); e = int_ineq(a / m, b / m)
            out.append('LE  ' + ' + '.join('%d*%s' % (x, n) for x, n in zip(e[:-1], names) if x) + ' <= %d' % e[-1])
        return out
    H = ConvexHull(Q)
    seen = set()
    for eq in H.equations:
        a_red, b_red = eq[:-1], -eq[-1]
        a = a_red @ Vt[:r]; b = b_red + a @ c
        m = np.abs(a).max(); e = tuple(int_ineq(a / m, b / m))
        if e in seen:
            continue
        seen.add(e)
        assert np.all(P @ np.array(e[:-1], float) <= e[-1] + 1e-6), 'rounded facet violated by a data point'
        out.append('LE  ' + ' + '.join('%d*%s' % (x, n) for x, n in zip(e[:-1], names) if x) + ' <= %d' % e[-1])
    return out


out = open(sys.argv[1], 'w')
S1, S2, S3 = [], {}, []
for fn in sys.argv[2:]:
    Z = np.load(fn); k = int(Z['k'])
    B, T, A = split(Z['R'], k)
    m = k + 1
    for X in (B, A):
        u, v = X['u'], X['v']
        for j in range(2, k + 1):
            ok = u[:, j - 1] > 0
            sm = u[:, j] - X['Dmin'][:, j]
            S1.append(np.stack([u[:, j - 2], u[:, j - 1], u[:, j], v[:, j - 1], v[:, j], sm], 1)[ok])
    H, L = T[:, 0], T[:, 1]
    sl = T[:, 5:5 + m]
    for j in range(1, k + 1):
        pos = np.where(j < L, 0, np.where(j == L, 1, np.where(j < H, 2, np.where(j == H, 3, np.where(j == H + 1, 4, 5)))))
        V = np.stack([B['u'][:, j - 1], B['u'][:, j], B['v'][:, j], A['u'][:, j - 1], A['u'][:, j], A['v'][:, j]], 1)
        for p in range(6):
            S2.setdefault(p, []).append(V[pos == p])
        if j >= 2:
            sel = (L <= j) & (j <= H) & (B['u'][:, j - 1] > 0)
            S3.append(np.stack([B['u'][:, j - 2], B['u'][:, j - 1], B['u'][:, j], B['v'][:, j - 1], sl[:, j]], 1)[sel])
P1 = np.vstack(S1)
out.write('== (1) states: %d vectors\n' % len(P1))
for f in hull_facets(P1, ['u2', 'u1', 'u0', 'v1', 'v0', 'smax']):
    out.write(f + '\n')
names = ['u1', 'u0', 'v0', "u1'", "u0'", "v0'"]
for p, lab in enumerate(['j < L', 'j = L', 'L < j < H', 'j = H (L < H or L = H)', 'j = H+1', 'j > H+1']):
    P = np.vstack(S2[p])
    out.write('== (2) transitions, level %s: %d vectors\n' % (lab, len(P)))
    for f in hull_facets(P, names):
        out.write(f + '\n')
P3 = np.vstack(S3)
out.write('== (3) slack at the node used: %d vectors\n' % len(P3))
for f in hull_facets(P3, ['u2', 'u1', 'u0', 'v1', 's']):
    out.write(f + '\n')
out.close()
print(open(sys.argv[1]).read())
