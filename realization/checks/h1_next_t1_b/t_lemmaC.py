"""exact test of h1_next Lemma C on kills of killable spaces with x = 2b - 2 (W(n) = 0 is allowed by Lemma C):
when the first block has n = 2b - 2 and Lambda lies in M_n, the down stage f_(n+1) (node c) has a history in L_c
(Lemma A (i), control), and the next stage f_(n+2) (node c') has c' != c and no history in L_(c') cap M_(n+1)."""
import random, sys
from fractions import Fraction as Fr
import kx, spaces, kills
rng = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 5)

def hist_in_L(S, f, c, Mprev, Lam):
    """is S f in R(L_c cap span(Mprev)) ?"""
    Ec = kx.nullspace([[t - c * r for t, r in zip(S.Tm[i], S.Rm[i])] for i in range(S.x)], S.m)
    Lc = kx.intersect(Lam, Ec, S.m)
    LcM = kx.intersect(Lc, kx.span(Mprev, S.m), S.m)
    if not LcM: return False
    return kx.contains(kx.span([S.R(l) for l in LcM], S.x), [S.S(f)], S.x)

cases = [('sharp6', spaces.node_space(6, [(3, 2), (7, 2)])), ('k6 (-2,2),(1/2,2)', spaces.node_space(6, [(-2, 2), (Fr(1, 2), 2)])),
         ('k8 chains (2,2..3),(5,2..3)', spaces.node_space(8, [(2, 2), (2, 3), (5, 2), (5, 3)])),
         ('b4 k9 (1,2),(2,2),(5,2)', spaces.node_space(9, [(1, 2), (2, 2), (5, 2)]))]
for name, Wp in cases:
    S = kx.Space(Wp)
    Lam = kx.nullspace(S.Sm, S.m)
    tally = {}
    for i in range(int(sys.argv[2]) if len(sys.argv) > 2 else 12):
        s = kills.random_kill(S, rng, ['rand', 'new', 'mix'][i % 3])
        if not s['complete']: tally['incomplete'] = tally.get('incomplete', 0) + 1; continue
        n = s['kinds'].index('d') if 'd' in s['kinds'] else S.m
        M = s['f']
        lam = len(kx.intersect(kx.span(M[:n], S.m), Lam, S.m))
        key = ['n=%d' % n, 'lam=%d' % lam]
        if n == 2 * S.b - 2 and lam == S.b and n + 2 <= S.m:
            c, c2 = s['nodes'][n], s['nodes'][n + 1]
            key += ['f_(n+1) history in L_c: %s' % hist_in_L(S, M[n], c, M[:n], Lam),
                    "c' != c: %s" % (c2 != c), "f_(n+2) has a history in L_c': %s" % hist_in_L(S, M[n + 1], c2, M[:n + 1], Lam)]
        key = tuple(key); tally[key] = tally.get(key, 0) + 1
    print('%s x=%d b=%d' % (name, S.x, S.b))
    for k, v in sorted(tally.items(), key=str): print('   ', k, v)
