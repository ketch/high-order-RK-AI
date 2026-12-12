"""pipe_check.py MODE [K...]  (check B, Diagnostic 2): pipeline counts.
MODE n1:   own N1(k) = 1 + r_1 + ... + r_k + T(r_k - 1) (Theorem 1 of quadratic/construct/NOTES.md; r_i = least r with T(r) >= i),
           compared with constants_diag/pipe_counts.json for k = 4..45.
MODE tail: N_pipe(k) = quadratic/construct/layers_opt.opt(k, 5) (the stored setting) at the given k, compared with pipe_counts.json.
MODE full: layers_opt.opt(k) without the tail restriction (complete shortest-path search; limit 2e7 states) at the given k."""
import sys, json, time, os
HERE = os.path.dirname(os.path.abspath(__file__))
# repository layout: ../../constants_diag/pipe_counts.json and ../../quadratic/construct/layers_opt.py; on the workstation copies next to this file
PJ = next(p for p in (os.path.join(HERE, '../../constants_diag/pipe_counts.json'), os.path.join(HERE, 'pipe_counts.json')) if os.path.exists(p))
pipe = {int(k): v for k, v in json.load(open(PJ))['counts'].items()}
mode, ks = sys.argv[1], [int(x) for x in sys.argv[2:]]
if mode == 'n1':
    T = lambda m: m*(m + 1)//2
    def r(i):
        x = 0
        while T(x) < i: x += 1
        return x
    N1 = lambda k: 1 + sum(r(i) for i in range(1, k + 1)) + T(r(k) - 1)
    bad = [(k, N1(k), pipe[k][1]) for k in range(4, 46) if N1(k) != pipe[k][1]]
    print('N1(k), k = 4..45: differences from pipe_counts.json:', bad, ' N1(10) =', N1(10), ' N1(40) =', N1(40))
    sys.exit(0)
sys.path.insert(0, os.path.join(HERE, 'quadratic_construct')); sys.path.insert(0, os.path.join(HERE, '../../quadratic/construct')); sys.argv = ['x']
import layers_opt as L
for k in ks:
    t = time.time()
    try:
        c = L.opt(k, 5)[0] if mode == 'tail' else L.opt(k, None, limit=2*10**7)[0]
    except AssertionError as e:
        c = 'limit'
    print(mode, 'k', k, 'count', c, 'pipe_counts.json N_pipe', pipe.get(k, [None])[0], '%.1fs' % (time.time() - t), flush=True)
