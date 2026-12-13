"""Planted abstract configurations for the linear algebra of Lemmas 1, 2 (Sections 5, 6 of NOTES.md), over F_101.

X = K^5 plays U_7(12), pi = the first three coordinates (kernel = U_7(15)), K a nonzero vector of the kernel.
U = <u1, u2>; the maps t, J on U are planted with pi(t u) = C_S pi(u), pi(J u) = A_S pi(u) and random kernel parts
(this is all the proofs use, besides u_s != 0).  Cases: generic block (x != z), planted parallel relation, three
equal nodes, and two negative cases that violate (B3) or (B2)."""
import random, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fq import Fq
from collections import Counter

q = 101
F = Fq(q)
rnd = random.Random(5)
R = lambda: rnd.randrange(q)


def mat_inv(M):
    n = len(M)
    Rr, pv = F.rref([list(r) + [int(i == j) for j in range(n)] for i, r in enumerate(M)])
    assert pv == list(range(n))
    return [r[n:] for r in Rr]


def mm(A, B): return [[sum(A[i][k] * B[k][j] for k in range(len(B))) % q for j in range(len(B[0]))] for i in range(len(A))]
def mv(A, v): return [sum(A[i][k] * v[k] for k in range(len(v))) % q for i in range(len(A))]


def block(kind):
    while True:
        P = [[R() for _ in range(3)] for _ in range(3)]
        if F.det(P):
            break
    Pi = mat_inv(P)
    x, z = R(), R()
    while z == x:
        z = R()
    E = [[0, 0, 0], [0, 0, 0], [0, 0, 0]]
    if kind in ('generic', 'parallel'):
        D = [[x, 0, 0], [0, x, 0], [0, 0, z]]
        E[0][1] = 1                       # basis (G, e*, F): A e* = G
    elif kind == 'equal':
        D = [[x, 0, 0], [0, x, 0], [0, 0, x]]
        E[0][1] = 1
        z = x
    elif kind == 'A=0':
        D = [[x, 0, 0], [0, R(), 0], [0, 0, z]]
    elif kind == '[C,A]!=0':
        D = [[x, 0, 0], [0, (x + 1) % q, 0], [0, 0, z]]
        E[0][1] = 1                       # couples two different nodes
    C = mm(mm(P, D), Pi)
    A = mm(mm(P, E), Pi)
    G = [P[i][0] for i in range(3)]
    return C, A, x, z, G


def lift(p3): return list(p3) + [R(), R()]


def run(kind):
    C, A, x, z, G = block(kind)
    K = [0, 0, 0, 1 + R() % (q - 1), R()]
    if kind == 'parallel':
        lam, k = 1 + R() % (q - 1), R()
        cg = 1 + R() % (q - 1)
        u1 = lift([g * cg % q for g in G])
        Ju1 = lift(mv(A, u1[:3]))
        tu1 = [(x * a - lam * b - k * c) % q for a, b, c in zip(u1, Ju1, K)]
        assert tu1[:3] == mv(C, u1[:3])
    else:
        u1 = [R() for _ in range(5)]
        tu1, Ju1 = lift(mv(C, u1[:3])), lift(mv(A, u1[:3]))
    u2 = [R() for _ in range(5)]
    tu2, Ju2 = lift(mv(C, u2[:3])), lift(mv(A, u2[:3]))
    t_ = lambda a: F.lin((a[0], tu1), (a[1], tu2))
    J_ = lambda a: F.lin((a[0], Ju1), (a[1], Ju2))
    rows = lambda y: [[(a - y * b) % q for a, b in zip(tu1, u1)], [(a - y * b) % q for a, b in zip(tu2, u2)], Ju1, Ju2, K]
    res = {}
    res['q(x)=0'] = F.det(rows(x)) == 0
    res['q(z)=0'] = F.det(rows(z)) == 0
    N = F.lker(rows(x))
    res['kernel dim at x'] = len(N)
    ok_i = ok_ii = True
    par = False
    combos = []
    for _ in range(3):
        cf = [R() for _ in N]                       # one random coefficient per kernel vector
        combos.append([sum(c * w[i] for c, w in zip(cf, N)) % q for i in range(5)])
    for v in N + combos:
        if not any(v):
            continue
        cs, cp = v[:2], v[2:4]
        us, up = F.lin((cs[0], u1), (cs[1], u2)), F.lin((cp[0], u1), (cp[1], u2))
        # (i): rank(u_p, J u_s, K, J u_p, t u_p) <= 4
        ok_i &= F.rank([up, J_(cs), K, J_(cp), t_(cp)]) <= 4
        if any(up) and F.rank([us, up]) == 1:
            par = True
            ok_ii &= F.rank([Ju1, Ju2, us, K, J_(cs)]) <= 3
    res['(i) for all relations at x'] = ok_i
    res['parallel relation found'] = par
    if par:
        res['joint (ii)'] = ok_ii
    return res


out = Counter()
for kind in ('generic', 'parallel', 'equal', 'A=0', '[C,A]!=0'):
    for _ in range(200):
        for k_, v in run(kind).items():
            out['%-10s %s: %s' % (kind, k_, v)] += 1
for k_ in sorted(out):
    print('%5d  %s' % (out[k_], k_))
