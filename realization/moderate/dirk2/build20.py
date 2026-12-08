"""Order 20 with 41 stages: first block with front 9 (22 stages, flag9.py) plus one single evaluation stage, and the end block with 18 stages (endblock20.py).
usage: python3 build20.py first_block.json digits outfile [order of the series test]"""
import sys, json, time, numpy as np, mpmath as mp
def write(A, b, f, dig, head):
    with open(f, 'x') as g:
        for h in head: g.write('# '+h+'\n')
        for i in range(len(b)):
            for j in range(i+1):
                if A[i, j] != 0: g.write('a %d %d %s\n' % (i+1, j+1, mp.nstr(A[i, j], dig)))
        for i in range(len(b)):
            if b[i] != 0: g.write('b %d %s\n' % (i+1, mp.nstr(b[i], dig)))
if __name__ == '__main__':
    mp.mp.dps = int(sys.argv[2])
    from endblock20 import core_order20; from assemble import first_block, join, add_single; from refine import Sys, refine; from seed10 import load; from trees import max_defect; from series import test
    T = time.time(); d = json.load(open(sys.argv[1])); C = core_order20((-1, 1)); phys = [1-v for v in C['nodes']]; near = lambda t: min(phys, key=lambda v: abs(v-t)); a = near(d['a']); tg = [near(t) for t in d['targets']]; sg = [near(t) for t in d['single']]
    assert max(abs(float(u)-v) for u, v in zip([a]+tg+sg, [d['a']]+d['targets']+d['single'])) < 1e-9
    S = Sys(10, d['steers'], 9, tg, a); x, dep, free = refine(S, d['x']); As, bs = load(); Af, Pf, mk, w = first_block(As, bs, 10, a, d['steers'], 9, tg, x); Af, Pf, m2 = add_single(Af, Pf, sg)
    size = lambda A: mp.nstr(max(abs(v) for v in A.ravel()), 5); print('first block', len(Af), 'stages, defect', mp.nstr(w, 3), 'max', size(Af))
    A, b, err = join(Af, Pf, mk+m2, [a]+tg+sg, C, mp.mpf(10)**(-mp.mp.dps//3)); print('stages', len(b), 'merge defect', mp.nstr(err, 3), 'max|A|', size(A), 'max|b|', mp.nstr(max(abs(v) for v in b), 5), flush=True)
    print('series test, orders 1..:', ['%.0e' % v for v in test(A, b, int(sys.argv[4]) if len(sys.argv) > 4 else 21)], round(time.time()-T), flush=True)
    write(A, b, sys.argv[3], mp.mp.dps-20, ['real DIRK method of classical order 20 with 41 stages (numerical)', 'end block and gluing: D. K. Zhang, dzhang314/RKResearch; linearization: M. Moenius, doi:10.5281/zenodo.24887326'])
