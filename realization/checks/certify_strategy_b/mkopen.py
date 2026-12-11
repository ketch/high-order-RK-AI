"""Dump the opening tableau (A, c, z) and the rows that the authors' bookkeeping knows, for one stored second part.
Uses the authors' openings.py / build12.hidden only as a data source (same hidden parameters as fullsys.py: seed 1).
usage: python3 mkopen.py SECOND.json OUT.json   (run with REPO=<path of realization/>)"""
import sys, os, json
R = os.environ['REPO']; M = os.path.join(R, 'moderate')
sys.path[:0] = [os.path.join(M, 'explicit20to22'), os.path.join(M, 'explicit9')]
sys.dont_write_bytecode = True
from real import *
import openings as OP
from build12 import hidden
mp.mp.dps = 160
D = json.load(open(sys.argv[1]))
O = json.load(open(os.path.join(M, 'explicit9', 'data', 'openings.json')))[D['op']-1]
par = OP.root(O['fam'], mpf(O['par'][:40]))
assert abs(par - mpf(O['par'])) < mpf(10)**-150, "stored root"
nodes = [float(t) for t in D['x']]+[float(s[1]) for s in D['stages']]+[(1-float(m))/float(D['d']) for m in D['marks']]+[1/float(D['d'])]
hid = hidden(O['fam'], par, 1, nodes)
S, W = OP.build15(O['fam'], par, hid, ('w', 'p', 'p', 'w'), False, False); OP.row9(S, W)
s = lambda x: mp.nstr(x, 155, strip_zeros=False)
out = {'fam': O['fam'], 'par': s(par), 'hidden': [s(h) for h in hid], 'n': S.n,
       'A': [[s(v) for v in r[:S.n]] for r in S.A], 'c': [s(v) for v in S.c], 'z': [s(v) for v in S.z],
       'rows': [[o, [s(v) for v in f]] for o, f, r in S.rows]}
json.dump(out, open(sys.argv[2], 'w'))
print("opening", O['fam'], "stages", S.n, "rows", [(o, len(f)) for o, f, r in S.rows])
