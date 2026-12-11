"""Over F_q: for random openings (stages 1-8, y), scan the parameter p of the stage-8/9 design and count the p with
C(p) = 0 (cut [6,7] at the special node z); for each such p, try to finish the play.  usage: scan_fq.py q nopen npmax seed"""
import sys, random, time
from gengine import FqField
from construct import opening, middle, finish, PAT7, stage_unique

q, nop, npm, seed = (int(a) for a in sys.argv[1:5])
F = FqField(q)
rnd = random.Random(seed)
for o in range(nop):
    t0 = time.time()
    try:
        S8, y, c1, c2 = opening(7, F, rnd, PAT7)
    except AssertionError as e:
        print('opening failed', e); continue
    x11 = F.c(rnd.randrange(1, q))
    zeros, fails = [], {}
    for pv in range(npm):
        p = F.c(pv)
        h = [a + p * b for a, b in zip(c1, c2)]
        try:
            S, z, f, C, nuz = middle(S8, y, h, x11)
        except AssertionError as e:
            fails[str(e)[:60]] = fails.get(str(e)[:60], 0) + 1
            continue
        if F.iszero(C):
            # does it hold for another x11 too?  and can the play be finished?
            x2 = F.c(rnd.randrange(1, q))
            try:
                _, _, _, C2, _ = middle(S8, y, h, x2)
                other = F.iszero(C2)
            except AssertionError as e:
                other = 'err ' + str(e)[:40]
            ok = None
            try:
                if S.isused(z):
                    ok = 'z used'
                else:
                    T, L = stage_unique(S, z, 7, 6)
                    ok = 'cut [%d,7]' % L
                    if L == 6:
                        T = finish(T, PAT7, 12, rnd)
                        ok = 'finished, u_7 = %d, d = %s' % (len(T.U[7]), T.d())
            except AssertionError as e:
                ok = 'fail: ' + str(e)[:80]
            zeros.append((pv, F.s(z), other, ok))
    print('opening %d (y = %s): %d zeros of C among p < %d: %s; failures %s  [%.0f s]' % (o, F.s(y), len(zeros), npm, zeros, fails, time.time() - t0), flush=True)
