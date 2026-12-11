"""Scan of the depth-oriented pipeline construction (pipe.py): for each order p, split n (dense order) and generation
mode, build modulo P, test the order (series_order, two systems), and compute depth, stages and the least width W(D)
for D = depth..depth+40 (sched.py). Usage: python3 scan.py OUT.jsonl P1 P2 ... [--modes double,top] [--dn 0,1,2]"""
import sys, os, json, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import pipe
from nldepth import analyze
from series import series_order
args = [a for a in sys.argv[1:] if not a.startswith('--')]
opts = dict(a[2:].split('=') for a in sys.argv[1:] if a.startswith('--'))
out = open(args[0], 'a')
modes = opts.get('modes', 'double').split(',')
dns = [int(x) for x in opts.get('dn', '0').split(',')]
for p in map(int, args[1:]):
    for dn in dns:
        n = (p - 1) // 2 + dn
        if p - n - 2 < 0:
            continue
        for mode in modes:
            t = time.time()
            try:
                A, w, info = pipe.method(p, pipe.doubling_gens(n, mode), n=n)
            except Exception as x:
                out.write(json.dumps(dict(p=p, n=n, mode=mode, error=str(x)[:300])) + '\n'); out.flush()
                continue
            t1 = time.time()
            o = [series_order(A, w, p, sd) for sd in (1, 2)]
            res = analyze(A, w, p, None)
            d = res['depth']
            Ds = sorted(set([D for D in range(d, d + 6)] + [p + k for k in (0, 1, 2, 3, 4, 6, 8, 10, 12, 15, 20, 25, 30, 40)]
                            + [d + k for k in (8, 10, 15, 20, 30, 40)]))
            res = analyze(A, w, p, [D for D in Ds if D >= d])
            res.update(info, mode=mode, series_order=o, build_s=round(t1 - t, 1), sched_s=round(time.time() - t1, 1))
            out.write(json.dumps(res) + '\n'); out.flush()
            print(p, n, mode, res['stages'], res['depth'], o, flush=True)
