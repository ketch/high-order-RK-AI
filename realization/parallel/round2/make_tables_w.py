"""Like ../make_tables.py, but also stores the order (number of vertices) of each tree, so that psearch_w.jl can impose
the weighted (prefix) conditions beta.Phi(t) = r!/(gamma(t) (r+a)!) of PREFIX_LEMMA.md (weight omega_a = (1-t)^a/a!).
Usage: python3 make_tables_w.py OUTDIR s:p [s:p ...] [--lin]   (needs search/rkfast.py, search/rkorder.py on sys.path)"""
import json, os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'search'))
from rkfast import Evaluator
from rkorder import all_trees, gamma, order

def caterpillar(t):
    nonleaf = [c for c in t if len(c) > 0]
    return len(nonleaf) <= 1 and all(caterpillar(c) for c in t)

out = sys.argv[1]; lin = '--lin' in sys.argv
for sp in [a for a in sys.argv[2:] if a != '--lin']:
    s, p = map(int, sp.split(':'))
    trees = None
    if lin:
        trees = [t for t in all_trees(p) if caterpillar(t)]
        assert len(trees) == 2 ** (p - 1)
    ev = Evaluator(s, p, trees=trees); T = ev.table
    name = f'tablew_s{s}_p{p}{"_lin" if lin else ""}.json'
    json.dump({'s': s, 'p': p, 'n': T.n, 'levels': [[v.tolist() for v in L] for L in T.levels],
               'selected': T.selected.tolist(), 'gamma': [gamma(t) for t in ev.trees],
               'order': [order(t) for t in ev.trees]},
              open(os.path.join(out, name), 'w'))
    print(name, 'trees', len(ev.trees), 'table entries', T.n)
