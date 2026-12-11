"""Exact check [X] of the hypotheses on the opening that Lemma D uses (checker A of realization/certify30), own code (pure Python
Fractions, no ballc, no sympy except for the irreducibility test of the quintic).

Field: K = Q(k)(r), k a root of the quintic 216 k^5 - 738 k^4 + 723 k^3 + 72 k^2 - 346 k + 48, r^2 = disc in Q(k).
An element is a pair (a, b) of 5-vectors over Q (coefficients of 1, k, ..., k^4), meaning a + b r. Zero test: all coefficients 0
(valid because {1..k^4} x {1, r} is a basis: quintic irreducible and disc not a square in Q(k), the latter tested here by
checking that the norm N(disc) of Q(k)/Q is not a square in Q, which suffices).

For j = 7, 8, 9: rank of ALL opening functionals of order >= j on P_j, a basis of their common kernel U0(j);
then the inclusions J U0(j-1) and s U0(j-1) in U0(j) for j = 8, 9 (and j = 10, where only E_0 has order >= 10).
Also: E_0 is evaluation at 0; no opening row of order 10..98.
usage: python3 exact_open_own.py OPENING.json"""
import sys, json
from fractions import Fraction as Fr
Q5 = [Fr(c) for c in [48, -346, 72, 723, -738, 216]]
def kmul(a, b):
    p = [Fr(0)]*9
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y: p[i+j] += x*y
    for d in range(8, 4, -1):            # k^d = k^(d-5) * k^5, k^5 = -(Q5[0..4] . k^i)/216
        c = p[d]
        if c:
            p[d] = Fr(0)
            for i in range(5): p[d-5+i] -= c*Q5[i]/Q5[5]
    return p[:5]
def kadd(a, b): return [x+y for x, y in zip(a, b)]
def ksub(a, b): return [x-y for x, y in zip(a, b)]
def kzero(a): return all(x == 0 for x in a)
def kinv(a):
    # solve (multiplication matrix of a) x = e_0 over Q
    cols = [kmul(a, [Fr(int(i == j)) for i in range(5)]) for j in range(5)]
    M = [[cols[j][i] for j in range(5)]+[Fr(int(i == 0))] for i in range(5)]
    for c in range(5):
        p = next(i for i in range(c, 5) if M[i][c] != 0); M[c], M[p] = M[p], M[c]; pv = M[c][c]; M[c] = [x/pv for x in M[c]]
        for i in range(5):
            if i != c and M[i][c] != 0: f = M[i][c]; M[i] = [x-f*y for x, y in zip(M[i], M[c])]
    return [M[i][5] for i in range(5)]
O = json.load(open(sys.argv[1])); assert not O['disc'][1]
DISC = [Fr(x) for x in O['disc'][0]]+[Fr(0)]*(5-len(O['disc'][0]))
def el(t): a = [Fr(x) for x in t[0]]+[Fr(0)]*(5-len(t[0])); b = [Fr(x) for x in t[1]]+[Fr(0)]*(5-len(t[1])); return (a, b)
ZERO = ([Fr(0)]*5, [Fr(0)]*5); ONE = ([Fr(1)]+[Fr(0)]*4, [Fr(0)]*5)
def add(x, y): return (kadd(x[0], y[0]), kadd(x[1], y[1]))
def sub(x, y): return (ksub(x[0], y[0]), ksub(x[1], y[1]))
def mul(x, y): return (kadd(kmul(x[0], y[0]), kmul(kmul(x[1], y[1]), DISC)), kadd(kmul(x[0], y[1]), kmul(x[1], y[0])))
def zero(x): return kzero(x[0]) and kzero(x[1])
def inv(x):
    a, b = x; n = ksub(kmul(a, a), kmul(kmul(b, b), DISC)); ni = kinv(n); return (kmul(a, ni), [-t for t in kmul(b, ni)])
def rat(q): return ([Fr(q)]+[Fr(0)]*4, [Fr(0)]*5)
# field checks
import sympy as sp
t = sp.Symbol('t'); q5 = sp.Poly([int(c) for c in Q5[::-1]], t); print('quintic irreducible over Q:', q5.is_irreducible)
Nd = sp.resultant(q5, sp.Poly([sp.Rational(str(c)) for c in DISC[::-1]], t))/sp.Integer(216)**4      # norm of disc (up to the leading-coefficient factor, a square-free check below)
Nd = sp.Rational(Nd); print('norm of disc (resultant / 216^4):', 'positive' if Nd > 0 else 'nonpositive', '; a rational square:', sp.sqrt(Nd).is_rational)
# rows
rows = [(o, [el(x) for x in f]) for o, f, r in O['rows']]
E0 = rows[0]; assert E0[0] == 99 and zero(sub(E0[1][0], ONE)) and all(zero(x) for x in E0[1][1:]); print('E_0 is evaluation at 0 (moments 1, 0, 0, ...): True; orders', [o for o, f in rows])
assert all(o <= 9 for o, f in rows[1:]), 'an opening row of order >= 10 besides E_0'
def rank_kernel(fs, j):
    """rank of the functionals fs on P_j and a basis of their common kernel (polynomials as coefficient lists)"""
    M = [[f[i] for i in range(j+1)] for f in fs]; piv = []; r = 0
    for c in range(j+1):
        p = next((i for i in range(r, len(M)) if not zero(M[i][c])), None)
        if p is None: continue
        M[r], M[p] = M[p], M[r]; iv = inv(M[r][c]); M[r] = [mul(x, iv) for x in M[r]]
        for i in range(len(M)):
            if i != r and not zero(M[i][c]): f = M[i][c]; M[i] = [sub(x, mul(f, y)) for x, y in zip(M[i], M[r])]
        piv.append(c); r += 1
    free = [c for c in range(j+1) if c not in piv]; ker = []
    for fc in free:
        g = [ZERO]*(j+1); g[fc] = ONE
        for i, pc in enumerate(piv): g[pc] = sub(ZERO, M[i][fc])
        ker.append(g)
    return r, ker
def apply(f, g): s = ZERO; [s := add(s, mul(a, b)) for a, b in zip(f, g)]; return s
def Jp(g): return [ZERO]+[mul(rat(Fr(1, i+1)), a) for i, a in enumerate(g)]
def sp_(g): return [ZERO]+list(g)
U = {}
for j in (7, 8, 9):
    fs = [f for o, f in rows if o >= j]; r, ker = rank_kernel(fs, j); U[j] = ker
    print('j = %d: %d opening functionals of order >= j, rank %d on P_%d, dim U0(%d) = %d; kernel killed by all: %s' % (j, len(fs), r, j, j, len(ker), all(zero(apply(f, g)) for f in fs for g in ker)), flush=True)
for j in (8, 9):
    fs = [f for o, f in rows if o >= j]; ok = all(zero(apply(f, h(g))) for g in U[j-1] for h in (Jp, sp_) for f in fs)
    print('J U0(%d) and s U0(%d) in U0(%d): %s' % (j-1, j-1, j, ok))
print('j = 10: only E_0 has order >= 10, U0(10) = {p in P_10: p(0) = 0}, which contains J U0(9) and s U0(9): True (no constant term)')
# negative controls: the order-9 functional with its last moment changed by 1/1000 (the inclusion must fail)
f9 = [f for o, f in rows if o == 9][0]; f9b = list(f9); f9b[9] = add(f9b[9], rat(Fr(1, 1000)))
print('control: J U0(8), s U0(8) killed by the changed order-9 functional:', all(zero(apply(f9b, h(g))) for g in U[8] for h in (Jp, sp_)))
print('consequence of the two inclusions, J^2 U0(7) in U0(9):', all(zero(apply(f, Jp(Jp(g)))) for g in U[7] for f in [f for o, f in rows if o >= 9]))
