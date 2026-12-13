"""Negative control with own code: the Gb left end at the place used by cgpt/order14-24/bb/gb/check.py
(prime 1000039, k = 794614, scale c = 228351; formulas for s, p from that README).  Own testB (lemmas.py):
it must fail at both roots of q, in the independent branch, as check.py states.  Also prints q(y) for comparison
with the quadratic printed in check.log."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fq import Fq, KC
from lemmas import LeftData, quad_roots, testB_ends, testB_gb

p = 1000039
F = Fq(p)
k, c = 794614, 228351
iv = F.inv
d = (36 * k**4 - 432 * k**3 + 801 * k**2 - 315 * k + 31) % p
Pun = -(612 * k**4 - 1338 * k**3 + 722 * k**2 - 78 * k) % p
P = Pun * iv(d) % p
s = ((11682 * k**3 - 135441 * k**2 + 206868 * k + 24123) * Pun
     + (198594 * k**3 - 353550 * k**2 + 123619 * k + 105261) * d) * iv(83669) % p * iv(d) % p
print('d, p, s at the place:', d, P, s, '  s^2-4p != 0:', (s * s - 4 * P) % p != 0, ' p != 0:', P != 0)


def mul(f, g):
    r = [0] * (len(f) + len(g) - 1)
    for i, a in enumerate(f):
        for j, b in enumerate(g):
            r[i + j] = (r[i + j] + a * b) % p
    return r


qq = [1]
for root in (0, 1, iv(2), k):
    qq = mul(qq, [(-root) % p, 1])               # q = t (t-1) (t-1/2) (t-k), unit variable
m = [P, (-s) % p, 1]
g = F.J(F.J(qq))
b = mul(m, qq)
sc = lambda f: [a * pow(iv(c), i, p) % p for i, a in enumerate(f)]   # physical: f(t/c)
U = [F.pad(sc(g), 8), F.pad(sc(b), 8)]
K = F.pad(KC, 8)
gen = U + [F.T(u) for u in U] + [F.J(u) for u in U] + [K]
r = F.rank([F.pad(v, 8) for v in gen])
print('rank of U + tU + JU + <K> =', r)
U7 = [F.pad(v, 8) for v in gen]
if r == 4:
    U7.append(F.pad(sc(mul(m, F.J(qq))), 8))
    print('added m Jq; rank', F.rank(U7))
R, pv = F.rref(U7)
D = LeftData(F, U, R)
Q = D.quad()
print('q(y) =', Q, ' (as signed residues:', [a if a < p // 2 else a - p for a in Q], ')')
roots = quad_roots(F, Q)
print('roots of q in F_p:', roots)
for y in roots:
    N = F.lker(D.rows5(y))
    us, up = D.us_up(N[0])
    ind = F.rank([us, up]) == 2
    print('  y =', y, 'kernel dim', len(N), 'independent', ind, 'Lemma 2 (i) holds:', D.cond_i(us, up))
print('testB (ends/p4lib logic):', testB_ends(D))
print('testB (gb/check.py logic):', testB_gb(D))
if not roots:
    from ext2 import lemma2_at_root
    print('q irreducible over F_p: test at the root y of q in F_p[y]/(q) = F_{p^2} (the other root is its Frobenius '
          'conjugate, so the verdict is the same there):', lemma2_at_root(D, Q))
