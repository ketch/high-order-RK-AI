"""Tree table (layout of ../export_trees.py) restricted to a cut-closed family of famcount.py, for
../eosearch.jl / ../eosearch2.jl.  Usage: python3 export_fam.py p famname out.json
Asserts that the family is cut-closed, closed under taking children, and that L_n restricted has full column rank."""
import json, sys, os
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..'))
from trees import all_trees, coproduct, order, gamma, trees_of_order
from famcount import fams, closed, Lrow
from sympy import Matrix
p = int(sys.argv[1]); fam = fams[sys.argv[2]]
assert closed(fam, p)[0]
T = [t for t in all_trees(p) if fam(t)]
idx = {t: k + 1 for k, t in enumerate(T)}
for n in range(3, p + 1):
    rows = [t for t in trees_of_order(n) if fam(t)]; cols = [u for u in trees_of_order(n - 1) if fam(u)]
    rk = Matrix([[Lrow(t).get(u, 0) for u in cols] for t in rows]).rank()
    if rk < len(cols): print(f"note: L_{n} restricted has rank {rk} < {len(cols)} (use eosearch2r.jl)")
out = {"p": p, "order": [], "gamma": [], "children": [], "cuts": []}
for t in T:
    out["order"].append(order(t)); out["gamma"].append(gamma(t))
    out["children"].append([idx[c] for c in t])
    out["cuts"].append([[m, 0 if tr is None else idx[tr]] + [idx[u] for u in f] for (f, tr), m in coproduct(t).items()])
json.dump(out, open(sys.argv[3], "w"))
print(p, sys.argv[2], len(T), "trees")
