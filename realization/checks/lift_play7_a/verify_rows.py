"""Checker A's independent verifier of distinct-node one-end game plays (written from the definition; no code shared with
realization/lift_play7/ or relaxed_games/).

Formulation used (dual, "row" form): after stages 1..m-1, U_j = {p in P_j : nu_i(p) = 0 for every earlier stage i with
order H_i >= j}, because each move replaces U_j by U_j cap ker nu for j <= H.  So with M_j = span of the restrictions nu_i|P_j
(i < m, H_i >= j):
  * nu kills W_x(H) = J U_(H-1) + (t-x) U_(H-1)  <=>  nu o J and nu o (t-x), as functionals on P_(H-1), lie in M_(H-1);
  * nu does not kill U_H                          <=>  nu|P_H is not in M_H;
  * level j <= H drops                            <=>  nu|P_j is not in M_j;
  * U_k = 0 at the end                            <=>  M_k = P_k^*.
Scalars lie in Q or in K = Q(a), a^2 + g1 a + g0 = 0 (g irreducible over Q).  A K-matrix is replaced by its regular
representation over Q (each entry c -> the 2x2 matrix of multiplication by c on the basis (1, a)); then rank_Q = 2 rank_K.
Ranks are computed with python-flint fmpq_mat (exact).
Also prints, per stage, the slack u_H - dim W_x(H) at the node and the minimum over 4 random rational nodes.

usage: python verify_rows.py file.json key [pattern]      key = k7, k8, k9, k10
"""
import sys, json, random
from flint import fmpq, fmpq_mat

sys.set_int_max_str_digits(0)
Z = json.load(open(sys.argv[1]))
key = sys.argv[2]
fp = Z.get('field_poly')
if fp:
    g0, g1, g2 = [fmpq(*map(int, s.split('/'))) if '/' in s else fmpq(int(s)) for s in fp]
    assert g2 == 1
    disc = g1 * g1 - 4 * g0
    # irreducible over Q iff disc is not the square of a rational
    from math import isqrt
    p_, q_ = int(disc.p), int(disc.q)
    is_sq = p_ >= 0 and isqrt(p_) ** 2 == p_ and isqrt(q_) ** 2 == q_
    assert not is_sq, 'field polynomial reducible'
    B = 2
else:
    g0 = g1 = None
    B = 1


def q(s):
    s = str(s)
    if '/' in s:
        a, b = s.split('/')
        return fmpq(int(a), int(b))
    return fmpq(int(s))


def sc(c):
    """scalar -> (c0, c1)"""
    if isinstance(c, list):
        c0 = q(c[0])
        c1 = q(c[1]) if len(c) > 1 else fmpq(0)
        assert len(c) <= 2
    else:
        c0, c1 = q(c), fmpq(0)
    if B == 1:
        assert c1 == 0
    return (c0, c1)


def kmul(a, b):
    if B == 1:
        return (a[0] * b[0], fmpq(0))
    return (a[0] * b[0] - g0 * a[1] * b[1], a[0] * b[1] + a[1] * b[0] - g1 * a[1] * b[1])


def ksub(a, b): return (a[0] - b[0], a[1] - b[1])
def kscale(a, r): return (a[0] * r, a[1] * r)
def kz(a): return a[0] == 0 and a[1] == 0


def blk(c):
    """matrix of multiplication by c on the Q-basis (1, a), as rows"""
    if B == 1:
        return [[c[0]]]
    return [[c[0], -g0 * c[1]], [c[1], c[0] - g1 * c[1]]]


def qmat(rows, n):
    """regular representation of a K-matrix (list of K-rows of length n) as a Q-matrix"""
    out = []
    for r in rows:
        assert len(r) == n
        bl = [blk(c) for c in r]
        for i in range(B):
            out.append([bl[j][i][l] for j in range(n) for l in range(B)])
    return out


def qrank(qrows, ncols):
    if not qrows:
        return 0
    return fmpq_mat(len(qrows), ncols, [e for r in qrows for e in r]).rank()


def krank(rows, n):
    r = qrank(qmat(rows, n), B * n)
    assert r % B == 0
    return r // B


def qnull(qrows, ncols):
    """Q-basis of the null space {v : Mv = 0} (columns), via rref"""
    if not qrows:
        return [[fmpq(int(i == j)) for i in range(ncols)] for j in range(ncols)]
    R, r = fmpq_mat(len(qrows), ncols, [e for rr in qrows for e in rr]).rref()
    piv = []
    for i in range(r):
        piv.append(next(j for j in range(ncols) if R[i, j] != 0))
    out = []
    for f in range(ncols):
        if f in piv:
            continue
        v = [fmpq(0)] * ncols
        v[f] = fmpq(1)
        for i, pc in enumerate(piv):
            v[pc] = -R[i, f]
        out.append(v)
    return out


play = [(sc(x), H, [sc(c) for c in nu]) for x, H, nu in Z['results'][0][key]]
if len(sys.argv) > 3:                 # negative control: perturb one stage, the check must then fail
    kind, sst = sys.argv[3].split(':')
    i = int(sst) - 1
    x, H, nu = play[i]
    if kind == 'node':
        x = (x[0] + fmpq(1, 7), x[1])
    else:
        nu = nu[:2] + [(nu[2][0] + 1, nu[2][1])] + nu[3:]      # (a change of nu[0] alone adds a multiple of ev_0, which stage 1 allows)
    play[i] = (x, H, nu)
    print('NEGATIVE CONTROL: perturbed', kind, 'of stage', i + 1)
k = play[0][1]
n = k + 1
for _, H, nu in play:
    assert len(nu) == n and 0 <= H <= k
rnd = random.Random(777)
gnodes = [(fmpq(rnd.randint(10 ** 5, 10 ** 6), rnd.randint(1, 101)), fmpq(0)) for _ in range(4)]


def Mrows(m, j):
    return [nu[:j + 1] for (_, H, nu) in play[:m] if H >= j]


def dimW(m, H, x):
    """dim_K W_x(H) before stage m (Q-forms: U_(H-1) basis from the null space)"""
    if H == 0:
        return 0
    M = Mrows(m, H - 1)
    Ub = qnull(qmat(M, H), B * H) if M else qnull([], B * H)
    W = []
    for v in Ub:                      # v: Q-coords of a polynomial of degree <= H-1, entries (i, l) at index B*i + l
        p = [(v[B * i], v[B * i + 1] if B == 2 else fmpq(0)) for i in range(H)]
        Jp = [(fmpq(0), fmpq(0))] + [kscale(p[i], fmpq(1, i + 1)) for i in range(H)]
        Tp = [ksub(p[i - 1] if i >= 1 else (fmpq(0), fmpq(0)), kmul(x, p[i]) if i < H else (fmpq(0), fmpq(0))) for i in range(H + 1)]
        for w in (Jp, Tp):
            W.append([w[i][l] for i in range(H + 1) for l in range(B)])
    r = qrank(W, B * (H + 1))
    assert r % B == 0
    return r // B


nodes = []
cuts = []
for m, (x, H, nu) in enumerate(play):
    st = m + 1
    assert all(x != y for y in nodes), 'stage %d: repeated node' % st
    assert all(kz(c) for c in nu[H + 1:]), 'stage %d: nu not supported on P_H' % st
    # nu does not kill U_H
    MH = Mrows(m, H)
    rH = krank(MH, H + 1)
    assert krank(MH + [nu[:H + 1]], H + 1) == rH + 1, 'stage %d: nu kills U_H' % st
    # nu kills W_x(H)
    if H >= 1:
        phiJ = [kscale(nu[i + 1], fmpq(1, i + 1)) for i in range(H)]
        phiT = [ksub(nu[i + 1], kmul(x, nu[i])) for i in range(H)]
        M1 = Mrows(m, H - 1)
        r1 = krank(M1, H)
        assert krank(M1 + [phiJ, phiT], H) == r1, 'stage %d: nu does not kill W_x(H)' % st
    # levels cut
    lev = [j for j in range(H + 1) if krank(Mrows(m, j) + [nu[:j + 1]], j + 1) == krank(Mrows(m, j), j + 1) + 1]
    L = lev[0]
    assert lev == list(range(L, H + 1)), 'stage %d: levels %s' % (st, lev)
    uH = (H + 1) - rH
    sl = uH - dimW(m, H, x)
    gs = min(uH - dimW(m, H, g) for g in gnodes)
    u_after = [(j + 1) - krank(Mrows(m + 1, j), j + 1) for j in range(n)]
    print('stage %2d: node %s, order %2d, cut [%d,%d], slack at node %d, min slack at 4 random nodes %d%s, u = %s' % (
        st, 'in Q' if kz((fmpq(0), x[1])) else 'in K\\Q', H, L, H, sl, gs, '  SPECIAL' if sl > gs else '', u_after), flush=True)
    nodes.append(x)
    cuts.append((H, L))
assert krank(Mrows(len(play), k), k + 1) == k + 1, 'U_k != 0'
d = [sum(1 for (_, H, _) in play if H < j) for j in range(n)]
print('PASS: %d stages, U_%d = 0, d = %s, distinct nodes: %d; cuts (H,L) = %s' % (len(play), k, d, len(set(nodes)), cuts))
if B == 2:
    print('field: a^2 + (%s) a + (%s) = 0, discriminant > 0: %s' % (g1, g0, disc > 0))
