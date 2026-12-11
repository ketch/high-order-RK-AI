"""Exact opening (opening 5, family IIa, 15 stages and the free row of order 9) for a stored second part, in the json layout of
cgpt/certify-26-27/make_open.py (fields args, A, c, z, rows, disc; elements of Q(k)(sqrt disc) as pairs of coefficient lists).

The hidden parameters are computed by the routine `hidden` of realization/moderate/explicit9/build12.py (seed 1, the nodes of the
stored second part), as in the build of the stored method, and rounded to 6 decimals there; so they are rational. They do not
change the spaces U(j), j >= 7 (only the opening tableau). The exact arithmetic is ChatGPT's opening5.py (cgpt/priority-work),
imported unchanged; its exactness is checked separately by realization/checks/orders20_23_exact/exact_opening.py.

usage: python3 -B make_opening.py REPO_COPY SECOND.json OUT.json [SWAP]
  SWAP (0 or 1, default 0): the swap argument of opening5.run (node order of the opening, as build12.py's 'sw'; certify29 addition)."""
import sys, os, json
root = os.path.abspath(sys.argv[1]); M = os.path.join(root, 'realization', 'moderate')
sys.path[:0] = [os.path.join(M, 'explicit20to22'), os.path.join(M, 'explicit9')]
sys.dont_write_bytecode = True
from real import mp, mpf
import openings as OP
from build12 import hidden
D = json.load(open(sys.argv[2])); O = json.load(open(os.path.join(M, 'explicit9', 'data', 'openings.json')))[D['op']-1]
assert D['op'] == 5 and O['fam'] == 'IIa'
mp.mp.dps = 115; par = OP.root(O['fam'], float(O['par']))
nodes = [float(t) for t in D['x']]+[float(s[1]) for s in D['stages']]+[(1-float(m))/float(D['d']) for m in D['marks']]+[1/float(D['d'])]
h = hidden(O['fam'], par, 1, nodes); h = [mp.nstr(t, 7) for t in h]
print('hidden parameters (6 decimals):', h, flush=True)
sys.path.insert(0, os.path.join(root, 'cgpt', 'priority-work'))
import opening5 as op
SWAP = bool(int(sys.argv[4])) if len(sys.argv) > 4 else False; print('swap', SWAP)
s = op.run(tuple(h), SWAP)
def val(x): return [[str(c) for c in v.to_list()[::-1]] for v in (op.q(x).a, op.q(x).b)]
obj = dict(args=list(h), swap=SWAP, A=[[val(t) for t in r] for r in s.A], c=[val(t) for t in s.c], z=[val(t) for t in s.z],
           rows=[[o, [val(t) for t in f], [val(t) for t in r]] for o, f, r in s.rows], disc=val(op.E(op.disc)))
json.dump(obj, open(sys.argv[3], 'w')); print('written', sys.argv[3], '; stages', len(s.c), '; row orders', [o for o, f, r in s.rows])
