"""Reproduce the b = 5 failure of Lemma I' (level 3 with x = 2b - 1 = 9) modulo 41 and test it exactly.
Spaces: check B's chain paths (k = 13): chains (7,1,2),(3,3,2) then B7, B3 (check B's case), chains (1,2,1),(4,1,2) r1 then B0, B4 and
(5,1,2),(3,-1,2) then B2, B5 (the note's two cases); the backward steps use random y (../h1_b/run_fam.backward_step).
usage: python3 -B b5_search.py SEED NTRY OUT.log"""
import sys, os, random, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..', 'h1_b'))
import run_fam as RF
from lemi import chain_space, invariants_q
import xclos, pclos
seed, ntry, outfn = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
rng = random.Random(seed); out = open(outfn, 'w')
def log(s): out.write(s + '\n'); out.flush()
CASES = [([(7, 1, 2), (3, 3, 2)], 0, [('B', 7), ('B', 3)]), ([(1, 2, 1), (4, 1, 2)], 1, [('B', 0), ('B', 4)]),
         ([(5, 1, 2), (3, -1, 2)], 0, [('B', 2), ('B', 5)])]
found = 0
for t in range(ntry):
    ch, r, steps = CASES[t % 3]
    W = chain_space(13, ch, r)
    for typ, c in steps:
        W = RF.backward_step(W, 13, c, typ, rng)
        if W is None: break
    if W is None: continue
    inv = invariants_q(W)
    if inv['b'] != 5 or inv['x'] < 9 or inv['mono']: continue
    S = xclos.Space(W)
    pm = pclos.closure_p(S, 41)
    line = 'case %d x=%d b=%d mod41 levels=%s' % (t % 3, inv['x'], inv['b'], pm[0] if pm else None)
    if pm and len(pm[0]) > 2:
        t0 = time.time()
        res, S, Sb = xclos.analyze(W, random.Random(t))
        pm53 = pclos.closure_p(S, 53)
        line += ' mod53 levels=%s EXACT levels=%s closure=%d/%d H=%s (%.0fs) basis=%s' % (pm53[0] if pm53 else None, res['dims'], res['closure'],
                 res['x'] + res['b'], res.get('H'), time.time() - t0, [[int(a) for a in w] for w in W])
        found += 1
    log(line)
    if found >= 3: break
log('# done')
