"""Term tables of eob.System (joint formulation, all trees) as JSON for eo7.jl, with a caterpillar flag per row.
Adapted from checks/seff7_b/export_tables.py. Usage: python3 export_tabs.py s p out.json"""
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import eob
s, p, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
S = eob.System(s, p)
rows = []
for r, t in enumerate(S.eqtrees):
    terms = []
    for (f, tr), m in eob.cuts(t).items():
        terms.append([m, [S.idx[u] + 1 for u in f], 0 if tr is None else S.idx[tr] + 1])
    rows.append({'tree': S.idx[t] + 1, 'gam': eob.gamma(t), 'order': eob.order(t), 'terms': terms,
                 'cat': bool(eob.is_cat(t))})
D = {'s': s, 'p': p, 'fam': 'all', 'nt': S.nt, 'children': [[c + 1 for c in ch] for ch in S.children],
     'order': [eob.order(t) for t in S.trees], 'gam': [eob.gamma(t) for t in S.trees],
     'btrees': [S.idx[t] + 1 for t in S.btrees], 'rows': rows, 'trees': [repr(t) for t in S.trees]}
json.dump(D, open(out, 'w'))
print('equations', len(rows), 'beta unknowns', len(S.btrees), 'caterpillar rows', sum(r['cat'] for r in rows))
