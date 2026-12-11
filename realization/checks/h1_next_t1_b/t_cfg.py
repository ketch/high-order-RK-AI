"""reproduce h1_t1's local counterexamples to T1(3) with own code"""
import random, time, sys, json
from fractions import Fraction as Fr
import kx, spaces, cfg
rng = random.Random(7)
base = '../../h1_t1/ex/'
for name in sys.argv[1:]:
    t0 = time.time()
    Wp = spaces.load(base + name + '.json'); U = spaces.load(base + name + '_U.json') if name != 'neg_cc' else spaces.load(base + 'cc_2_8_U.json')
    S = kx.Space(Wp)
    xp, bpp = kx.gap_of(U)
    L = S.L
    WcapQ = kx.intersect(S.W, kx.span([kx.pad(q, L) for q in kx.Q1(U)], L), L)
    print('==', name, 'x=%d b=%d mono=%s degW=%d ordW=%d | dimU=%d b\'\'=%d degU=%d ordU=%d dim(W cap Q)=%d' % (S.x, S.b, kx.has_monomial(Wp),
          max(kx.deg(w) for w in S.W), min(kx.ordp(w) for w in S.W), xp, bpp, max(kx.deg(u) for u in U), min(kx.ordp(u) for u in U), len(WcapQ)))
    blk = cfg.find_block(S, U, 4, rng)
    if blk is None:
        print('   no block of 4 + down stage inside P found')
    else:
        print('   block found: nodes', [str(c) for c in blk['nodes']], 'stage check', blk['ok_stage'], 'R inj on M4', blk['ok_inj'],
              'f5 down', blk['ok_down'], 'W(4) = U', blk['ok_U'])
    res = cfg.r1_r2(S, U, rng)
    print('   ', res, '%.1fs' % (time.time() - t0), flush=True)
