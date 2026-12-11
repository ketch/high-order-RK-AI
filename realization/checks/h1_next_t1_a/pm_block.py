"""pm_block.py -- checker A: h1_next 3.2, space ex_b3x4_pm.json (W = {w in V_6: w(1) = 0, (J^2 w)(1) = 0}, x = 4, b = 3).
Search node sequences in {0, 1} (the only nodes with L_c != 0 or N_c != 0: special polynomial c (c - 1)^2 at level 1)
for a first block of 3 new stages followed by a down stage; report U = W(3), its gap b'' and its exact closure."""
import itertools, random
from fractions import Fraction as Fr
import mycl as L, blocks as B
sp_ = L.Space(L.rows_to_polys(L.load_rows('../../h1_next/ex/ex_b3x4_pm.json')))
m, x = sp_.m, sp_.x
Kb = L.nullspace(sp_.Rm, m)
rng = random.Random(3)
found = 0
for seq in itertools.product([Fr(0), Fr(1)], repeat=4):
    M = []; ok = True
    for i, c in enumerate(seq[:3]):
        cand, _ = B.fparts(sp_, M, c)
        if not cand: ok = False; break
        co = [Fr(rng.choice([1, 2, 3, -1, -2, 5])) for _ in cand]
        f = [sum(a * v[k] for a, v in zip(co, cand)) for k in range(m)]
        if L.rank([sp_.R(g) for g in M + [f]], x) != i + 1: ok = False; break
        M.append(f)
    if not ok: continue
    cand, _ = B.fparts(sp_, M, seq[3])
    MK = L.span_basis(M + Kb, m)
    d1 = len(B.intersect(cand, MK, m)); d0 = len(B.intersect(cand, M, m))
    if d1 <= d0: 
        print('nodes', [str(c) for c in seq], 'block of 3 ok, no down stage'); continue
    found += 1
    U = B.kernel_on_W(sp_, M)
    spU = L.Space([u for u in U])
    lev, Sb, _ = L.closure(spU, random.Random(5))
    print('nodes', [str(c) for c in seq], 'down stage exists; dim U', spU.x, "b''", spU.b, 'U =', [str(a) for a in U[0] if True],
          'U closure levels', lev, 'killable', len(Sb) == spU.m, 'monomial in U', spU.has_monomial())
print('found', found)
