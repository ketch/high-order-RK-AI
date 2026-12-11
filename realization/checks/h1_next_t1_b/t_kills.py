import random, time, sys
import kx, spaces, kills
rng = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 3)
for name, Wp in [('ex_b3x3_sparse', spaces.load('../../h1_next/ex/ex_b3x3_sparse.json')),
                 ('sharp6 (3,2),(7,2)', spaces.node_space(6, [(3, 2), (7, 2)])),
                 ('checkA k=4 (1,0),(1,2)', spaces.node_space(4, [(1, 0), (1, 2)]))]:
    S = kx.Space(Wp)
    for mode in ['rand', 'down', 'new', 'mix'] * 2:
        t0 = time.time()
        s = kills.random_kill(S, rng, mode)
        fd = kills.first_down(S, s)
        print(name, mode, ''.join(s['kinds']), [str(c) for c in s['nodes']], 'complete' if s['complete'] else 'INCOMPLETE', fd, '%.1fs' % (time.time() - t0), flush=True)
