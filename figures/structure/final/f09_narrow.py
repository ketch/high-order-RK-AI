"""f09: the later stages use only a few combinations of the stages of the first part."""
import json

import numpy as np

from common import HERE, METHODS, PARTS
from figstyle import *

if __name__ == "__main__":
    R = json.loads((HERE / "cache" / "ranks.json").read_text())
    for n in R:
        assert R[n]["file"] == METHODS[n][3], f"{n}: run compute.py ranks {n}"
    fig, (ax, bx) = plt.subplots(2, 1, figsize=(10, 9), gridspec_kw=dict(height_ratios=[1.25, 1], left=0.095, right=0.985, top=0.865, bottom=0.085, hspace=0.42))
    p = 23
    P, s, r = PARTS[p], METHODS["erk23"][2], R["erk23"]["ranks"]
    m, X1, n1 = np.arange(1, s + 1), P["X1"], P["X1"] + P["w"]
    ax.plot(m, np.minimum(m, s + 1 - m), color=AXIS, linewidth=1.8)
    ax.plot(m, r, color=BLUE, linewidth=2, marker="o", markersize=4.5)
    ax.text(21.5, 24, "largest possible", ha="right", color=MUTED)
    ax.plot([X1, n1], [r[X1 - 1], r[n1 - 1]], "o", color=ORANGE, markersize=9, zorder=5)
    ax.annotate(f"after {X1} stages: {r[X1 - 1]} combinations", (X1, r[X1 - 1]), (X1 + 2.5, r[X1 - 1] - 5), va="center", arrowprops=dict(arrowstyle="-", color=MUTED))
    ax.annotate(f"after {P['w']} more stages: {r[n1 - 1]},\nthe degree of the\ndense output", (n1, r[n1 - 1]), (n1 + 4, r[n1 - 1] - 1.2), va="center", arrowprops=dict(arrowstyle="-", color=MUTED))
    ax.set(xlim=(0, s + 1), ylim=(0, 31.5), xlabel="number m of stages evaluated", ylabel="rank")
    ax.set_title(f"order {p}, {s} stages: number of combinations of the first m stages that are used later")
    clean(ax)
    for p, P in PARTS.items():
        r, X1, n1 = R[f"erk{p}"]["ranks"], P["X1"], P["X1"] + P["w"]
        at = X1 if p != 18 else X1 - 1  # order 18: one of the last stages of the first part comes earlier
        low = r[at - 1]
        assert low == P["I"] + 1 == P["n"] - P["w"] and r[n1 - 1] == P["n"] and low < r[at - 2] and low < r[at], p
        bx.bar(p, low, 0.72, color=ORANGE, edgecolor="white", linewidth=1.2)
        bx.bar(p, P["n"] - low, 0.72, bottom=low, color="#f9c3a5", edgecolor="white", linewidth=1.2)
        bx.text(p, low / 2, str(low), ha="center", va="center", fontsize=12)
        bx.text(p, P["n"] + 0.3, str(P["n"]), ha="center", va="bottom", fontsize=12)
        print(p, "after", at, "stages", low, "after", n1, P["n"])
    bx.set_xticks(list(PARTS), [f"{p}\n{PARTS[p]['X1'] - (p == 18)}" for p in PARTS])
    bx.text(-0.005, -0.033, "order\nafter stage", transform=bx.transAxes, ha="right", va="top", fontsize=10.5, color=MUTED, linespacing=1.35)
    bx.set(ylim=(0, 20.5), xlim=(17.4, 31.6), yticks=(0, 5, 10, 15), ylabel="combinations")
    bx.set_title("the narrow place in the explicit methods of orders 18 to 31, and the stage after which it occurs")
    clean(bx)
    bx.grid(False, axis="x")
    R_ = plt.Rectangle
    bx.legend(handles=[R_((0, 0), 1, 1, color=ORANGE, label="combinations used of the stages up to the narrow place"), R_((0, 0), 1, 1, color="#f9c3a5", label="added by the last stages of the first part; total: degree of the dense output")],
              loc="upper left", fontsize=11, borderaxespad=0.1)
    head(fig, "The second part of the method uses only a few combinations of the first part", "Rank of the block of (A; b) with rows > m and columns ≤ m.")
    save(fig, "f09_narrow")
