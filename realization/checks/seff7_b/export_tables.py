"""Write the term tables of eob.System (joint formulation) as JSON for eobj.jl.
Usage: python3 export_tables.py s p fam out.json   (fam: all | L3 | H3 | L4)"""
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import eob
FAMS = {'all': None, 'L3': lambda t: eob.leaves(t) <= 3, 'H3': lambda t: eob.height(t) <= 3,
        'L4': lambda t: eob.leaves(t) <= 4, 'CAT': lambda t: eob.is_cat(t)}
s, p, fam, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], sys.argv[4]
S = eob.System(s, p, fam=FAMS[fam])
rows = []
for r, t in enumerate(S.eqtrees):
    terms = []
    for (f, tr), m in eob.cuts(t).items():
        terms.append([m, [S.idx[u] + 1 for u in f], 0 if tr is None else S.idx[tr] + 1])
    rows.append({'tree': S.idx[t] + 1, 'gam': eob.gamma(t), 'order': eob.order(t), 'terms': terms})
D = {'s': s, 'p': p, 'fam': fam, 'nt': S.nt, 'children': [[c + 1 for c in ch] for ch in S.children],
     'order': [eob.order(t) for t in S.trees], 'gam': [eob.gamma(t) for t in S.trees],
     'btrees': [S.idx[t] + 1 for t in S.btrees], 'rows': rows, 'trees': [repr(t) for t in S.trees]}
json.dump(D, open(out, 'w'))
print(fam, 'equations', len(rows), 'beta unknowns', len(S.btrees), 'per order',
      [sum(1 for r in rows if r['order'] == n) for n in range(1, p + 1)])
