"""Over F_q: can the pattern of the k = 10 play (../relaxed_games/logs/r10_304_best.json, d_10 = 20, d_9 = 16) be continued
after stages 1-12 built with the design of construct.py (p solving C(p) = 0, found by scanning F_q)?  At each later stage:
generic stages random; at the special stages (14, 17, 19, 21) list all nodes x of F_q^* with slack above the generic slack at
level H, and whether a move at x can cut exactly [L, H].  usage: explore10_fq.py q ntrials seed"""
import sys, random
from gengine import FqField
from construct import opening, middle, stage_unique, generic_move

PAT10 = [(10, 0), (1, 1), (2, 2), (3, 2), (3, 3), (4, 4), (4, 3), (5, 4), (5, 4), (6, 5), (6, 5), (7, 6), (7, 5), (8, 6), (7, 6),
         (8, 7), (9, 7), (8, 7), (9, 8), (9, 8), (10, 8), (9, 8), (10, 9), (10, 9), (10, 9), (10, 9), (10, 10), (10, 10), (10, 10),
         (10, 10), (10, 10)]
SPECIAL = {14, 17, 19, 21}            # 1-based stage numbers (special at their top level)
q, ntr, seed = (int(a) for a in sys.argv[1:4])
F = FqField(q)
rnd = random.Random(seed)


def special_nodes(S, H):
    sl = {}
    for xv in range(1, q):
        x = F.c(xv)
        sl[xv] = S.slack(H, x)
    gen = min(sl.values())
    return gen, [xv for xv, s in sl.items() if s > gen]


for tr in range(ntr):
    try:
        S8, y, c1, c2 = opening(10, F, rnd, PAT10)
    except AssertionError as e:
        print('opening failed', e); continue
    x11 = F.c(rnd.randrange(1, q))
    S12 = None
    for pv in range(q):
        p = F.c(pv)
        try:
            S, z, f, C, _ = middle(S8, y, [a + p * b for a, b in zip(c1, c2)], x11)
        except AssertionError:
            continue
        if F.iszero(C) and not S.isused(z):
            T, L = stage_unique(S, z, 7, 6)
            if L == 6:
                S12 = T; break
    if S12 is None:
        print('trial', tr, 'no p'); continue
    S = S12
    log = []
    ok = True
    for i in range(12, len(PAT10)):
        H, L = PAT10[i]
        st = i + 1
        if st in SPECIAL:
            gen, sp = special_nodes(S, H)
            used = [xv for xv in sp if S.isused(F.c(xv))]
            free = [xv for xv in sp if not S.isused(F.c(xv))]
            cuts = []
            T = None
            for xv in free:
                for Lt in [L]:
                    R = generic_move(S, H, Lt, rnd, node=F.c(xv), tries=1)
                    cuts.append((xv, R is not None))
                    if R is not None and T is None:
                        T = R
            # also record possible cuts if [L,H] impossible
            log.append('stage %d (H=%d): generic slack %d, special nodes used %d, free %d, cut [%d,%d] possible at %d'
                       % (st, H, gen, len(used), len(free), L, H, sum(c for _, c in cuts)))
            if T is None:
                ok = False; break
            S = T
        else:
            T = generic_move(S, H, L, rnd)
            if T is None:
                log.append('stage %d generic failed' % st); ok = False; break
            S = T
    print('trial', tr, 'complete' if ok else 'stopped', '; '.join(log), ' d =', S.d() if ok else '', flush=True)
