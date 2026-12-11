"""Compare invariants of the state after stage 10 at the root p of C and at a generic rational p (seed as exact_build.py).
v_j = dim Delta(U_j), Delta(U) = {g in P_(j-1): g, Jg, tg in U}; vv_j = dim Delta(Delta(U_j)); dim T_x(U_j) at random x."""
import sys, random
from flint import fmpq
from gengine import QField, RFField, embed, nullspace, dot
from construct import opening, middle, stage9, stage_unique, PAT7

seed = int(sys.argv[1])
rnd = random.Random(seed)
Q, R = QField(), RFField()
while True:
    try:
        S8, y, c1, c2 = opening(7, Q, rnd, PAT7); break
    except AssertionError:
        pass
x11 = fmpq(rnd.choice([-1, 1]) * rnd.randint(61, 300), rnd.randint(1, 7))
S8r = embed(S8, R, R.from_q)
h = [R.from_q(a) + R.p * R.from_q(b) for a, b in zip(c1, c2)]
_, _, _, C, _ = middle(S8r, R.from_q(y), h, R.from_q(x11))
_, fac = C.n.factor()
roots = [(-g[0] / g[1], e) for g, e in fac if g.degree() == 1]


def delta(S, B, j):
    """basis of Delta(span B) in P_(j-1), B in P_j (vectors of length k+1)."""
    F, k = S.F, S.k
    if j == 0 or not B:
        return []
    Phi = S.ann(B, j)
    # g in P_(j-1): conditions phi(g) = phi(Jg) = phi(tg) = 0
    rows = []
    for ph in Phi:
        rows.append([ph[i] for i in range(j)])
        rows.append([ph[i + 1] / (i + 1) for i in range(j)])
        rows.append([ph[i + 1] for i in range(j)])
    N = nullspace(F, rows, j)
    return [v + [F.zero] * (k + 1 - j) for v in N]


def report(tag, S):
    k = S.k
    v = [len(delta(S, S.U[j], j)) for j in range(k + 1)]
    vv = [len(delta(S, delta(S, S.U[j], j), j - 1)) if j >= 1 else 0 for j in range(k + 1)]
    xs = [fmpq(rnd.randint(1000, 9999), 7) for _ in range(2)]
    T6 = [len(S.T(6, x)) for x in xs]; T5 = [len(S.T(5, x)) for x in xs]
    print('%-22s u %s v %s vv %s  dim T_x(U_6) at 2 random x %s, T_x(U_5) %s' % (tag, S.u(), v, vv, T6, T5), flush=True)


for tag, p in [('root (simple)', [r for r, e in roots if e == 1][0]), ('root (double)', [r for r, e in roots if e == 2][0]),
               ('generic p = 3/7', fmpq(3, 7)), ('generic p = -5', fmpq(-5))]:
    try:
        S = stage9(S8, [a + p * b for a, b in zip(c1, c2)], y)
        report(tag + ' after 9', S)
        S, L = stage_unique(S, y, 6, 5)
        report(tag + ' after 10', S)
        S, L = stage_unique(S, x11, 6, 5)
        report(tag + ' after 11', S)
    except AssertionError as e:
        print(tag, 'failed', e)
