"""negative controls for the configuration search (cfg.find_block): perturb s2 of valid X1 / K2 constructions by a
small multiple of a monomial (keeping b = 3 when possible) and check that no block of 4 + down stage is found."""
import random, sys
from fractions import Fraction as Fr
import kx, cfg, fam_t1
rng = random.Random(9)
cnt = {}
for kind, r, d, lam in [('x2', 2, 8, 3), ('x2', 3, 9, -1), ('x2', 2, 10, 0), ('x1', 2, 7, 3), ('x1', 3, 8, -1), ('x1', 2, 9, 5)]:
    for trial in range(3):
        W, U = (fam_t1.x2 if kind == 'x2' else fam_t1.x1)(r, d, Fr(lam), rng)
        if trial > 0:
            s2 = list(W[-1]); j = rng.randint(2, d); s2[j] += Fr(rng.choice([1, -1, 2]), 7); W = W[:-1] + [s2]
        S = kx.Space(W)
        blk = cfg.find_block(S, U, 4, rng) if S.b == 3 else None
        key = (kind, 'perturbed' if trial else 'original', 'b=%d' % S.b, 'block found' if blk else 'no block')
        cnt[key] = cnt.get(key, 0) + 1
        print(kind, r, d, lam, key, flush=True)
print(cnt)
