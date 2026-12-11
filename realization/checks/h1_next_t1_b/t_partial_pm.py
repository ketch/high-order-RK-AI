import random, sys
import kx, spaces, partial
rng = random.Random(11)
Wp = spaces.load('../../h1_next/ex/ex_b3x4_pm.json'); S = kx.Space(Wp)
print('ex_b3x4_pm x=%d b=%d' % (S.x, S.b))
for r in partial.first_blocks(S, rng, nblocks=8): print('  ', r)
Wp = spaces.node_space(6, [(3, 2), (7, 2)]); S = kx.Space(Wp)
print('control sharp6 x=%d b=%d (down stage after the block of 4 expected only with W(4) = 0, n = x, not reported)' % (S.x, S.b))
for r in partial.first_blocks(S, rng, nblocks=4): print('  ', r)
