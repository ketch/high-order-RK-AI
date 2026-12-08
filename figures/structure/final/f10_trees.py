"""f10: defects of all rooted trees and of linear problems span the same spaces in methods that have the full classical order."""
import json
import re

from common import HERE, METHODS, structure
from f06_excess import least
from figstyle import *


def rooted_trees(n):
    a = [0, 1]
    for m in range(1, n):
        a.append(sum(sum(d * a[d] for d in range(1, k + 1) if k % d == 0) * a[m - k + 1] for k in range(1, m + 1)) // m)
    return a


if __name__ == "__main__":
    T = json.loads((HERE / "cache" / "trees.json").read_text())
    a = rooted_trees(12)
    assert a[1:9] == [1, 1, 2, 4, 9, 20, 48, 115]
    defects = [sum(a[1:k + 2]) - (k + 1) for k in range(8)]  # forests with at most k vertices (trees with k + 1) minus the polynomials
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(10, 5.9), gridspec_kw=dict(width_ratios=[1.25, 1], left=0.065, right=0.985, top=0.79, bottom=0.1, wspace=0.16))
    kind, p, s, f = METHODS["erk23"]
    d, t = [len(x) for x in structure("erk23")["F"]], T["erk23"]
    assert t["file"] == f and t["trees"] == t["words"] == d
    ax.plot(range(8), defects, color=INK, linewidth=2)
    ax.plot(range(p), d, color=BLUE, linewidth=2, marker="o", markersize=6)
    q = range(1, p // 2 + 1)
    ax.plot(q, [least(k, False) for k in q], color=MUTED, linewidth=2, linestyle=(0, (4, 2)))
    assert all(d[k] >= least(k, False) for k in q)
    ax.text(6.0, 55, "number of\ntree defects", va="center")
    ax.text(14.2, 33.5, "their dimension in\nthis method", va="top")
    ax.text(11.6, least(11, False) - 1, "proven minimum\n(k ≤ p/2)", va="center", color=MUTED)
    ax.set(xlim=(0, p), ylim=(0, 64), xlabel="k", ylabel="dimension")
    ax.set_title(f"order {p}, {s} stages")
    clean(ax)
    # two methods with 19 stages: all trees of order <= 12, and linear problems only (from survey.txt)
    L = [l for l in (HERE / "survey.txt").read_text().splitlines() if l.startswith("realization/one_more/order12/methods/cat_s19_p12.txt")]
    assert len(L) == 1
    w, tr = [json.loads(re.search(k + r" (\[.*?\])", L[0]).group(1)) for k in ("words", "trees")]
    good = T["erk12"]
    assert good["trees"] == good["words"] == w and good["file"] == METHODS["erk12"][3]
    bx.plot(range(12), tr, color=ORANGE, linewidth=2, marker="s", markersize=6)
    bx.plot(range(12), w, color=BLUE, linewidth=2, marker="o", markersize=6)
    bx.text(0.3, 15.2, "all trees, method made\nfor linear problems only", va="center")
    bx.text(6.2, 6.4, "all trees, method of\nclassical order 12;\nalso: linear problems,\nboth methods", va="top")
    bx.set(xlim=(0, 11.4), ylim=(0, 20.5), xlabel="k", yticks=range(0, 20, 5))
    bx.set_title("two methods with 19 stages")
    clean(bx)
    head(fig, "Nonlinear order conditions add no dimensions in the methods of full classical order",
         "Dimension of the space spanned by the defects (stage vector minus its polynomial) of all products of trees\nwith at most k vertices in total, or only of those that occur for linear problems y′ = M(t)y.")
    save(fig, "f10_trees")
