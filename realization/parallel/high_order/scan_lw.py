"""Like scan_dp.py, but every generation and the linear second part use the fewest-layer sequences of
layersearch.py with layer width <= W (pipe.LAYER). Usage: python3 scan_lw.py OUT.jsonl --p=20,24 --w=4,5,6 [--maxn=2]"""
import sys, os, json, time, math
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import pipe, depthdp, nldepth
from nldepth import analyze
from series import series_order
opts = dict(a[2:].split('=') for a in sys.argv[2:] if a.startswith('--'))
out = open(sys.argv[1], 'a')
nldepth.TL['t'] = int(opts.get('tl', 5))
for p in map(int, opts['p'].split(',')):
    cands = depthdp.candidates(p, 1, int(opts.get('maxn', 2)))
    n0 = (p - 1) // 2
    cands.append((None, n0, tuple(pipe.doubling_gens(n0, 'double'))))
    seen = set()
    for W in map(int, opts['w'].split(',')):
        for pred, n, g in cands:
            gens = [tuple(x) for x in g]
            key = (W, n, tuple(gens))
            if key in seen:
                continue
            seen.add(key)
            pipe.LAYER['W'] = W
            t = time.time()
            try:
                A, w, info = pipe.method(p, gens, n=n)
            except Exception as x:
                out.write(json.dumps(dict(p=p, n=n, gens=gens, LW=W, error=str(x)[:300])) + '\n'); out.flush()
                continue
            t1 = time.time()
            o = [series_order(A, w, p, sd) for sd in (1, 2)]
            res = analyze(A, w, p, None)
            d = res['depth']
            Ds = sorted(set(list(range(d, d + 7)) + [d + 8, d + 10, d + 15] + [p + k for k in (4, 6, 8, 10, 12, 15, 20, 25, 30, 40)]
                            + [p + int(round(c * p ** 0.5)) for c in (1, 2, 3, 4, 5)]))
            res = analyze(A, w, p, [D for D in Ds if D >= d])
            res.update(info, mode='lw%d' % W, LW=W, series_order=o, build_s=round(t1 - t, 1),
                       sched_s=round(time.time() - t1, 1))
            out.write(json.dumps(res) + '\n'); out.flush()
            print(p, 'W', W, n, gens, 'depth', d, 'stages', res['stages'], o, flush=True)
