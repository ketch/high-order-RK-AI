# Checker B: (1) degenerate branches of the distinct-node opening, numerically in the U-game;
# (2) negative controls for System.verify.
import random
from engine import UGame, System, Q, inv

rng = random.Random(11)
k = 4
for label, nu3 in [('generic', None), ('nu_3(t)=0 (g=t)', [5, 0, 7]), ('nu_3(t^2)=0 (g=t^2)', [5, 3, 0])]:
    g = UGame(k).move(0, k, 0, rng)
    g = g.move(rng.randrange(1, Q), 1, 0, rng, extend=False)
    if nu3 is None:
        g = g.move(rng.randrange(1, Q), 2, 0, rng, extend=False)
    else:
        # stage 3 with a prescribed functional: emulate move() with fixed nu
        gg = g.copy()
        nu = nu3 + [0] * (k - 2)
        for j in range(3):
            vals = [sum(a * b for a, b in zip(nu, u)) % Q for u in gg.U[j]]
            if any(vals):
                i0 = next(i for i, v in enumerate(vals) if v); piv = gg.U[j][i0]; iv = inv(vals[i0])
                gg.U[j] = [[(a - vals[i] * iv * b) % Q for a, b in zip(u, piv)] for i, u in enumerate(gg.U[j]) if i != i0]
        gg.stages.append((rng.randrange(1, Q), 2, nu)); g = gg
    g = g.move(rng.randrange(1, Q), 3, 0, rng, extend=False)
    assert g is not None and g.stages[-1][1] == 3
    # stage 5, distinct node, order 4, any L
    opts5 = [g.move(rng.randrange(1, Q), 4, L, rng) for L in range(5)]
    opts5 = [o for o in opts5 if o is not None]
    res = f"{label}: dims after stage 4 {g.dims()}; order-4 stage 5 possible: {bool(opts5)}"
    if opts5:
        o = opts5[0]
        opts6 = [o.move(rng.randrange(1, Q), 4, L, rng) for L in range(5)]
        res += f"; dims after it {o.dims()}; order-4 stage 6 possible: {any(x is not None for x in opts6)}"
    print(res)

# negative controls
rng = random.Random(3)
k = 5
g = UGame(k).move(0, k, 0, rng)
plan = [(1, 0), (2, 0), (3, 0), (3, 0), (4, 0), (4, 0), (5, 0), (5, 0), (5, 0), (5, 0), (5, 0)]
for H, L in plan:
    g2 = g.move(rng.randrange(1, Q), H, L, rng)
    assert g2 is not None, (H, L)
    g = g2
print("game d", g.d(), "U_k dim", len(g.U[k]))
S = System(k)
for (x, h, nu) in g.stages:
    assert S.add_stage(x, h, nu[:h + 1], rng)
print("full system:", S.verify(k))
T = System(k); T.A = [list(r) for r in S.A[:-1]]; T.c = S.c[:-1]; T.eta = S.eta[:-1]
print("without last stage:", T.verify(k))
T = System(k); T.A = [list(r) for r in S.A]; T.c = list(S.c); T.eta = list(S.eta)
T.A[-1][3] = (T.A[-1][3] + 1) % Q
print("one entry of A perturbed:", T.verify(k))
T = System(k); T.A = [list(r) for r in S.A]; T.c = list(S.c); T.eta = list(S.eta)
T.c[-2] = (T.c[-2] + 1) % Q
print("one node perturbed:", T.verify(k))
