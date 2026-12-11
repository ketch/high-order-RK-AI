"""s2_chain.py -- checker A: dim S_2 (exact, all nodes) for the 13 b = 3 chain spaces of partial_b3_chain.log with a first
block of 4.  By h1_next Lemma A (i), a first block of 4 followed by a down stage has P = M_5 inside S_2, so it needs
dim S_2 >= 5; and by Lemma A (iii) it needs b'' = 2 for U = W(4)."""
import json, ast, random
import mycl as L
from wstar import E
for line in open('../../h1_next/logs/partial_b3_chain.log'):
    if not line.startswith('{'): continue
    d = json.loads(line)
    if d['b'] != 3 or d['x'] < 5 or 4 not in d['nblk']: continue
    desc = ast.literal_eval(d['desc'])
    rows = L.nullspace([E(j, xi, d['k']) for (xi, j0, Ln) in desc for j in range(j0, j0 + Ln + 1)], d['k'])
    sp_ = L.Space(L.rows_to_polys(rows))
    lev, S, _ = L.closure(sp_, random.Random(1), maxlev=2)
    print(d['desc'], 'x', sp_.x, 'b', sp_.b, 'levels S_1, S_2:', lev, 'rank of S_2 on W', L.rank([sp_.R(f) for f in S], sp_.x), flush=True)
