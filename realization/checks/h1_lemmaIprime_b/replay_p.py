"""Replay a family run (same generator loop as fam_x.py) and, for the spaces whose levels modulo 41 differ from the exact
levels in the given log, recompute the levels modulo several primes.  usage: python3 -B replay_p.py LOG FAMILY KMIN KMAX SEED BMAX"""
import sys, os, re, random
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..', 'h1_b'))
import run_fam as RF
from lemi import invariants_q, chain_space
import xclos, pclos
from fam_x import gen_algchain
log, fam, kmin, kmax, seed, bmax = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
pat = re.compile(r'levels=(\[[^\]]*\]) .*p41:(bad|\[[^\]]*\])')
L = [pat.search(l) for l in open(log) if pat.search(l)]
want = {i for i, m in enumerate(L) if m.group(2) != 'bad' and eval(m.group(1)) != eval(m.group(2))}
rng = random.Random(seed); seen = set(); idx = 0; attempts = 0
while idx <= max(want) and attempts < 10**6:
    attempts += 1
    k = rng.randint(kmin, kmax)
    if fam == 'backchain': cands = RF.gen_backchain(k, rng)
    elif fam == 'backward': cands = RF.gen_backward(k, rng)
    elif fam == 'algchain': cands = gen_algchain(k, rng)
    elif fam == 'backsharp':
        k0, ch = rng.choice(RF.SHARP); kk = k0 + rng.randint(0, 2)
        cands = RF.gen_backward(kk, rng, start=chain_space(kk, ch), maxsteps=rng.randint(1, 3))
    for W, d in cands:
        if not W: continue
        key = RF.key_of(W)
        if key in seen: continue
        seen.add(key)
        inv = invariants_q(W); x, b = inv['x'], inv['b']
        if b < 2 or b > bmax or x < 2 * b - 1 or inv['mono']: continue
        if idx in want:
            S = xclos.Space(W)
            res = {p: (pclos.closure_p(S, p) or [None])[0] for p in (41, 43, 47, 53, 59, 61, 67, 71)}
            print('space %d x=%d b=%d exact %s | %s | %s' % (idx, x, b, L[idx].group(1), ' '.join('%d:%s' % kv for kv in res.items()), d), flush=True)
        idx += 1
