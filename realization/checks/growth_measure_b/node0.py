# Checker B: reusing node 0 at stage 2. U-game without the row condition vs the row model (Lemma A).
import random
from engine import UGame, System, Q
rng = random.Random(1)
k = 3
g = UGame(k).move(0, k, 0, rng)
print("U-game without row condition, stage 2 with node 0, orders H that are legal:",
      [H for H in range(0, k + 1) if g.move(0, H, 0, rng) is not None],
      "; resulting d:", g.move(0, k, 0, rng).d() if g.move(0, k, 0, rng) else None)
S = System(k)
S.add_stage(0, k, [1, 0, 0, 0], rng)
from engine import rank
for H in range(0, k + 1):
    B = S.legal_nus(0, H)
    M = S.functionals(H)
    useful = rank(M + B, H + 1) > rank(M, H + 1) if B else False
    print(f"row model, stage 2 with node 0, order {H}: useful legal functional exists: {useful}")
