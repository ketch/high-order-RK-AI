"""The 20 polynomial equations with rational coefficients in 20 unknowns (NOTES.md, Section 5).
v = d, w, m1, m2, m3, X2, X3, X4, l1, l2, l3, k1..k4, r0..r4"""
from fractions import Fraction as Q
from build import pmul, J
NAMES = 'd w m1 m2 m3 X2 X3 X4 l1 l2 l3 k1 k2 k3 k4 r0 r1 r2 r3 r4'.split()
def moments(p, n): return [_sum(c * Q(1, k + l + 1) for l, c in enumerate(p)) for k in range(n)]
def _sum(it):
    r = 0
    for x in it: r = r + x
    return r
def equations(v):
    d, w, m1, m2, m3, X2, X3, X4 = v[:8]; l = v[8:11]; k = v[11:15]; r = v[15:20]; pi = [1, -1]
    for m in (m1, m2, m3): pi = pmul(pi, [1 - m, -1])                        # pi(1-s)
    p3 = pmul(pmul(pi, [w - 1, 1]), [-X4, 1]); p2 = pmul(p3, [-X3, 1]); p1 = pmul(p2, [-X2, 1]); M1, M2, M3 = (moments(p, 12) for p in (p1, p2, p3))
    q = pmul([0, -d, 1], [-d, 2]); E = []
    for u in (J(J(q)), J(J(J(q))), J(J([0] + q))): E.append(_sum(c * M1[i] for i, c in enumerate(u)))          # psi p_1 J vanishes on Jq, JJq, J(sq)
    for i in range(1, 6): E.append(M2[i + 1] * Q(1, i + 1) - l[0] * M1[i + 1] * Q(1, i + 1) - l[1] * M1[i + 1] - l[2] * M1[i])
    for i in range(1, 6): E.append(M3[i + 1] * Q(1, i + 1) - k[0] * M1[i + 1] * Q(1, i + 1) - k[1] * M1[i + 1] - k[2] * M1[i] - k[3] * M2[i])
    R = moments(pmul(pi, list(r)), 7)
    for i in range(7): E.append(R[i] - (1 if i == 0 else 0))
    return E, (M1, M2, M3)
