"""sharp_ctrl.py -- checker A: (1) the rows of h1_next ex/ex_b3x4_pm.json satisfy w(1) = 0 and (J^2 w)(1) = 0 and span a
4-dimensional space of polynomials of degree <= 6; (2) h1_next 3.2 control: in sharp6 (x = 4, b = 3) a first block of 4
new stages can be followed by a down stage (W(4) = 0), exactly over Q, nodes from {0, 3, 7} (level-1 special nodes)."""
import itertools, random
from fractions import Fraction as Fr
import mycl as L, blocks as B
rows = L.load_rows('../../h1_next/ex/ex_b3x4_pm.json')
P = L.rows_to_polys(rows)
ev = lambda p, z: sum(Fr(a) * Fr(z) ** j for j, a in enumerate(p))
print('pm: w(1) = 0 for all rows:', all(ev(p, 1) == 0 for p in P), '| (J^2 w)(1) = 0:', all(ev(L.Jp(L.Jp(p)), 1) == 0 for p in P),
      '| max degree', max(max(j for j, a in enumerate(p) if a != 0) for p in P), '| rank', L.rank([L.pad(p, 8) for p in P], 8))
sp_ = L.Space(L.rows_to_polys(L.load_rows('../h1_b/ex/sharp6.txt')))
m, x = sp_.m, sp_.x; Kb = L.nullspace(sp_.Rm, m); rng = random.Random(4); found = 0
for seq in itertools.product([Fr(0), Fr(3), Fr(7)], repeat=5):
    M = []; ok = True
    for i, c in enumerate(seq[:4]):
        cand, _ = B.fparts(sp_, M, c)
        if not cand: ok = False; break
        co = [Fr(rng.choice([1, 2, 3, -1, -2, 5])) for _ in cand]
        f = [sum(a * v[k] for a, v in zip(co, cand)) for k in range(m)]
        if L.rank([sp_.R(g) for g in M + [f]], x) != i + 1: ok = False; break
        M.append(f)
    if not ok: continue
    cand, _ = B.fparts(sp_, M, seq[4]); MK = L.span_basis(M + Kb, m)
    if len(B.intersect(cand, MK, m)) > len(B.intersect(cand, M, m)):
        found += 1; print('sharp6: block of 4 at nodes', [str(c) for c in seq[:4]], 'followed by a down stage at', seq[4])
print('sharp6: sequences with block of 4 + down stage:', found)
