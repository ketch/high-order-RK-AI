"""Entries of m' at the seed's stages with nodes 0 and 1 when {s1, s2} = {0, 1} (NOTES.md, Section 7): python3 t01.py seeds.jsonl nseeds e
S has order e-2 and node s1, T6 order e-1 and node s2; their functionals depend on s1, s2 only."""
import json
from parts import *
from seedlin import hp_refine
import numpy as np
mp.mp.dps = 60; e = int(sys.argv[3]); Q = SEED[e]; q = seedU(Q, e - 3)[0]; Jq = J(q)
for l in open(sys.argv[1]).read().splitlines()[:int(sys.argv[2])]:
    L = json.loads(l); assert L['Q'] == Q; A, b = hp_refine(np.array(L['v']), L['s'], Q, []); print("seed: b_1 %s, b_s %s, c_s %s" % (mp.nstr(b[0], 8), mp.nstr(b[-1], 8), mp.nstr(mp.fsum(A[-1]), 8)))
    for s1, s2 in ((mpf(0), mpf(1)), (mpf(1), mpf(0))):
        S = Sys(A, b, Q, False); n = S.n; bb = tx(q, s1); at = [0] if s1 == 0 else [n - 2, n - 1]
        nu = functional([(Jq, 0), (bb, 0), (q, 1)], e - 2); f = [-v for v in ft(nu, s1)]; m = S.row(e - 3, f); print("   S at %s: m' at the stages %s:" % (mp.nstr(s1, 2), [k + 1 for k in at]), [mp.nstr(m[k], 10) for k in at], end='; ')
        T = S.avail(e - 3); y, _ = solve([[t[0][d] for t in T] for d in range(e - 2)], f[:e - 2]); print("coefficients of E_0, E_1, mu, mu t, ...:", [mp.nstr(x, 10) for x in y])
