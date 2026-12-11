"""h1_next Section 3.3: exact levels, dim S_2 and rank of R on S_2 for ex_b3x3_sparse; 12 exact random kills"""
import random
import kx, spaces, kills
rng = random.Random(21)
Wp = spaces.load('../../h1_next/ex/ex_b3x3_sparse.json'); S = kx.Space(Wp)
dims, V, infos = S.closure(rng)
S1, _ = S.step([], rng); S2, _ = S.step(S1, rng)
print('x=%d b=%d mono=%s levels=%s nodes=%s' % (S.x, S.b, kx.has_monomial(Wp), dims, infos))
print('dim S_2 = %d, rank of R on S_2 = %d' % (len(S2), S.Rrank(S2)))
pats = {}
for i in range(12):
    s = kills.random_kill(S, rng, ['rand', 'down', 'new', 'mix'][i % 4])
    fd = kills.first_down(S, s)
    key = (''.join(s['kinds']), s['complete'], fd['n'], fd.get('xp'), fd.get('bpp'), fd.get('claimD'))
    pats[key] = pats.get(key, 0) + 1
print('kills (pattern, complete, n, x\', b\'\', Claim D):', pats)
