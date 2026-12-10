"""Write tree tables for the Julia search: python3 export_trees.py p out.json [cat]

With the third argument "cat", only caterpillars (every vertex has at most one non-leaf child) are kept: they
span a Hopf subalgebra (connections/NOTES.md, Proposition 1), so the cuts stay inside the set, and the
conditions are the effective-order conditions for linear problems y' = M(t) y.

For each tree (1-based index, sorted by order): order, gamma, children (indices), and the coproduct as a list
of [multiplicity, trunk index (0 = empty trunk), forest indices...] (forest may be empty)."""
import json
import sys
from trees import all_trees, coproduct, order, gamma

p = int(sys.argv[1])
T = all_trees(p)


def is_cat(t):
    return sum(1 for c in t if c != ()) <= 1 and all(is_cat(c) for c in t)


if len(sys.argv) > 3 and sys.argv[3] == "cat":
    T = [t for t in T if is_cat(t)]
idx = {t: k + 1 for k, t in enumerate(T)}
out = {"p": p, "order": [], "gamma": [], "children": [], "cuts": []}
ncuts = 0
for t in T:
    out["order"].append(order(t))
    out["gamma"].append(gamma(t))
    out["children"].append([idx[c] for c in t])
    cl = []
    for (f, tr), m in coproduct(t).items():
        cl.append([m, 0 if tr is None else idx[tr]] + [idx[u] for u in f])
    ncuts += len(cl)
    out["cuts"].append(cl)
with open(sys.argv[2], "w") as fh:
    json.dump(out, fh)
print(p, len(T), "trees,", ncuts, "distinct cut terms")
