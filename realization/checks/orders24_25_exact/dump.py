"""Runs the authors' programs in a scratch copy and writes the free rational numbers (gauges, charts, fixed coordinates) and their enclosures as plain data for the own programs.
The proof works for any values of the free numbers for which the tests pass; they are copied only so that both formulations have the same zero.
Also records every choice (pivot columns) made in every evaluation and the arguments of every certified solve.
usage: dump.py COPY SEED.json 24|25|pred OUT.json"""
import sys, os, runpy, json
from pathlib import Path
copy, seed, what, out = sys.argv[1:]; C = Path(copy).resolve()/'cgpt/certify-24'; seed = str(Path(seed).resolve()); out = str(Path(out).resolve()); sys.path.insert(0, str(C)); L = []
os.environ['RK_CERT_ORDER'] = '24' if what == 'pred' else what
fr = lambda x: x.mid().str(200, radius=False)                        # x: a ball of a rational number with at most 135 digits, or an enclosure
en = lambda x: (x.mid().str(1250, radius=False), x.rad().mag().str(10, radius=False))
if what == 'pred':
    sys.argv = ['predict25.py', seed]; g = runpy.run_path(str(C/'predict25.py'), run_name='__main__'); ch = g['chart']; d = [list(map(int, t)) for t in ch.decisions]
    json.dump(dict(gauges=[[[fr(t) for t in q[0]], int(q[1]), fr(q[2])] if k < 8 else [fr(t) for t in q] for k, q in enumerate(g['gauges'])], decisions=d, active=list(map(int, g['idx'])), init=[fr(t) for t in g['init']], box=[en(t) for t in g['expand'](g['box'])]), open(out, 'w'))
else:
    import certificate as ce
    co = ce.cols; ce.cols = lambda M: (L.append((len(M), co(M))), L[-1][1])[1]; sys.argv = ['build.py']; g = runpy.run_path(str(C/'build.py'), run_name='__main__'); S = g['S']
    ix = [list(map(int, r)) for n, r in L if n > 1][-15:-1]; assert [len(t) for t in ix] == [5, 3, 4, 5, 2, 3, 4, 5, 2, 3, 4, 5, 6, 7]
    json.dump(dict(ix=ix, nodes=[en(S.c[15+i]) for i in range(14)], functionals=[[en(t) for t in S.rows[-14-len(g['D']['xs'])+i][1]] for i in range(14)], V=[en(t) for t in g['V']], c=[fr(t) for t in ce.c], order=what,
        A=[[en(t) for t in r] for r in g['A']], b=[en(t) for t in g['bb']]), open(out, 'w'))
