import random, sys
from fractions import Fraction as Fr
import kx, spaces, fam_t1
rng = random.Random(5)
# compare with h1_t1's ex files: same spaces?
def same(Wa, Wb):
    L = max(max(len(p) for p in Wa), max(len(p) for p in Wb))
    A = kx.span([kx.pad(p, L) for p in Wa], L); B = kx.span([kx.pad(p, L) for p in Wb], L)
    return A == B
for (r, d, lam, fn) in [(2, 8, 3, 'cc_2_8'), (2, 9, 0, 'cc0_2_9')]:
    outs = [fam_t1.x2(r, d, lam, rng)[0] for _ in range(3)]
    ref = spaces.load('../../h1_t1/ex/%s.json' % fn)
    print(fn, 'mine equals file:', [same(o, ref) for o in outs], 'three q choices give one space:', same(outs[0], outs[1]) and same(outs[1], outs[2]))
for (r, d, lam, fn) in [(2, 7, 3, 'x1_2_7_3'), (2, 8, 3, 'x1_2_8_3'), (3, 8, -1, 'x1_3_8_-1'), (2, 8, 0, 'x1_2_8_0')]:
    outs = [fam_t1.x1(r, d, lam, rng)[0] for _ in range(3)]
    ref = spaces.load('../../h1_t1/ex/%s.json' % fn)
    print(fn, 'mine equals file:', [same(o, ref) for o in outs], 'three q choices give one space:', same(outs[0], outs[1]) and same(outs[1], outs[2]))
