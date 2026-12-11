"""own closure, block search and (R1)/(R2) on the saved sweep spaces of h1_t1 (ex/sweep/*.json)"""
import random, glob, os, time
import kx, spaces, cfg
rng = random.Random(4)
for fn in sorted(glob.glob('../../h1_t1/ex/sweep/*_U.json')):
    base = fn[:-7]
    t0 = time.time()
    Wp = spaces.load(base + '.json'); U = spaces.load(fn)
    S = kx.Space(Wp)
    blk = cfg.find_block(S, U, 4, rng)
    res = cfg.r1_r2(S, U, rng)
    print(os.path.basename(base), 'x=%d b=%d' % (S.x, S.b), 'block', None if blk is None else ([str(c) for c in blk['nodes']], all(blk[k] for k in ('ok_stage', 'ok_inj', 'ok_down', 'ok_U'))),
          'R1', res.get('R1'), 'R2', res['R2'], 'levels', res['levels'], 'killable', res['killable'], '%.1fs' % (time.time() - t0), flush=True)
