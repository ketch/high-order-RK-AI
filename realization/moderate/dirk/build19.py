"""Order 19 with 37 stages.  usage: python3 build19.py prefix.json digits_of_precision outfile"""
import sys, json, time, numpy as np, mpmath as mp
if __name__ == '__main__':
    mp.mp.dps = int(sys.argv[2])
    from endblock import core_order19; from assemble import first_block, join; from refine import Sys, refine; from seed10 import load; from trees import max_defect; from series import test
    T = time.time(); d = json.load(open(sys.argv[1])); best = None
    for br in (1, -1):
        C = core_order19(br)
        if best is None or max(abs(v) for v in C['A'].ravel()) < max(abs(v) for v in best['A'].ravel()): best = C
    C = best; phys = [1-v for v in C['nodes']]; near = lambda t: min(phys, key=lambda v: abs(v-t)); a = near(d['a']); tg = [near(t) for t in d['targets']]
    assert max(abs(float(u)-v) for u, v in zip([a]+tg, [d['a']]+d['targets'])) < 1e-9
    S = Sys(10, d['steers'], 9, tg, a); x, dep, free = refine(S, d['x']); print('free unknowns', [(int(i), mp.nstr(x[i], 8)) for i in free], 'time', time.time()-T, flush=True)
    As, bs = load(); Af, Pf, mk, w = first_block(As, bs, 10, a, d['steers'], 9, tg, x); print('first block', len(Af), 'stages, defect', mp.nstr(w, 3), 'max', mp.nstr(max(abs(v) for v in Af.ravel()), 5))
    A, b, err = join(Af, Pf, mk, [a]+tg, C, mp.mpf(10)**(-mp.mp.dps//3)); print('stages', len(b), 'merge defect', mp.nstr(err, 3), 'max|A|', mp.nstr(max(abs(v) for v in A.ravel()), 5), 'max|b|', mp.nstr(max(abs(v) for v in b), 5), flush=True)
    print('series test, orders 1..:', ['%.0e' % v for v in test(A, b, int(sys.argv[4]) if len(sys.argv) > 4 else 21)], time.time()-T, flush=True)
    print('all trees:', ['%.0e' % v for v in max_defect(A, b, 10)], time.time()-T)
    with open(sys.argv[3], 'w') as f:
        for i in range(len(b)):
            for j in range(i+1):
                if A[i, j] != 0: f.write('a %d %d %s\n' % (i+1, j+1, mp.nstr(A[i, j], mp.mp.dps-15)))
        for i in range(len(b)):
            if b[i] != 0: f.write('b %d %s\n' % (i+1, mp.nstr(b[i], mp.mp.dps-15)))
