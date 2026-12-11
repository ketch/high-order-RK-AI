"""Builds the pipeline construction for the generation lists and splits with the least predicted depth (depthdp.py),
checks the order (series_order modulo P, two systems), and computes depth, stages and W(D). Usage:
python3 scan_dp.py OUT.jsonl P1 P2 ... [--slack=1] [--maxn=12]"""
import sys, os, json, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import pipe, depthdp
from nldepth import analyze
from series import series_order
args = [a for a in sys.argv[1:] if not a.startswith('--')]
opts = dict(a[2:].split('=') for a in sys.argv[1:] if a.startswith('--'))
out = open(args[0], 'a')
import nldepth
nldepth.TL['t'] = int(opts.get('tl', 30))
for p in map(int, args[1:]):
    for pred, n, g in depthdp.candidates(p, int(opts.get('slack', 1)), int(opts.get('maxn', 12))):
        gens = [tuple(x) for x in g]
        t = time.time()
        try:
            A, w, info = pipe.method(p, gens, n=n)
        except Exception as x:
            out.write(json.dumps(dict(p=p, n=n, gens=gens, error=str(x)[:300])) + '\n'); out.flush()
            continue
        t1 = time.time()
        o = [series_order(A, w, p, sd) for sd in (1, 2)]
        res = analyze(A, w, p, None)
        d = res['depth']
        if opts.get('dset') == 'small':
            Ds = sorted(set([d, d + 1, d + 2, d + 4, d + 6, d + 10] + [p + k for k in (10, 15, 20, 30, 40)]
                            + [p + int(round(c * p ** 0.5)) for c in (2, 3, 4, 5)]))
        else:
            Ds = sorted(set([D for D in range(d, d + 6)] + [p + k for k in (0, 1, 2, 3, 4, 6, 8, 10, 12, 15, 20, 25, 30, 40)]
                            + [d + k for k in (8, 10, 15, 20, 30, 40)]))
        res = analyze(A, w, p, [D for D in Ds if D >= d])
        res.update(info, mode='dp', predicted_depth=pred, series_order=o, build_s=round(t1 - t, 1),
                   sched_s=round(time.time() - t1, 1))
        out.write(json.dumps(res) + '\n'); out.flush()
        print(p, n, gens, 'pred', pred, 'depth', res['depth'], 'stages', res['stages'], o, flush=True)
