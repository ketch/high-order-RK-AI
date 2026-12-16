"""f04: order of every single stage, and of its best combination with earlier stages."""
from common import PARTS, rkstruct, structure
from figstyle import *


def panel(ax, name, size):
    D = structure(name)
    s, p = D["stages"], D["order"]
    assert D["own_trees"] == D["own_linear"] and len(D["F"]) == p
    own, com = D["own_trees"][1:s], [min(v, p - 1) for v in rkstruct.combined_orders(D["F"], s)[1:]]
    assert all(a <= b for a, b in zip(own, com)) and com[-1] == p - 1
    x = range(2, s + 1)
    ax.vlines(x, own, com, color="#dcdcdc", linewidth=1.5, zorder=1)
    ax.plot(x, com, "o", color=BLUE, markersize=size + 1, zorder=3)
    ax.plot(x, own, "s", color=ORANGE, markersize=size - 0.5, zorder=4)
    ax.axhline(p - 1, color=MUTED, linewidth=1.3, zorder=2)
    ax.set(xlim=(0, s + 1), ylim=(0, p * 1.04))
    ax.set_title(f"order {p}, {s} stages" + (" (DIRK)" if D["kind"] == "DIRK" else ""))
    clean(ax)
    return own, com, s, p


if __name__ == "__main__":
    fig = plt.figure(figsize=(10, 9.2))
    g = fig.add_gridspec(2, 3, height_ratios=[1.75, 1], left=0.06, right=0.985, top=0.83, bottom=0.065, hspace=0.36, wspace=0.17)
    ax = fig.add_subplot(g[0, :])
    own, com, s, p = panel(ax, "erk23", 6)
    P = PARTS[p]
    n1 = P["X1"] + P["w"]
    seed = 19  # the first part starts with the method of order 12 with 19 stages (realization/moderate/explicit9/NOTES.md, Section 1)
    assert own[seed - 1] == 12 and set(own[P["X1"] - 1:]) == {P["n"]}
    ax.set_ylim(0, 27.5)
    for a, b, t in ((1, seed, "method of order 12\n(19 stages, scaled)"), (seed + 1, n1, "stages 20 to 30:\ndense output"), (n1 + 1, s, "second part: 30 stages for the linearized correction")):
        ax.axvspan(a - 0.5, b + 0.5, color="#f3f3f3" if a != seed + 1 else "#e6e6e6", linewidth=0, zorder=-2)
        ax.text((a + b) / 2, 27, t, ha="center", va="top", fontsize=11)
    ax.text(0.8, p - 0.8, "p − 1 = 22, needed for the result", fontsize=10.5, color=MUTED, va="bottom")
    ax.text(45.5, P["n"] - 0.8, f"every single stage has order {P['n']}", ha="center", va="top", fontsize=11.5)
    ax.text(13, 2.9, "order 4", ha="center", va="top", fontsize=11.5)
    ax.text(39, 18.4, "combinations climb to order 22", ha="center", fontsize=11.5)
    ax.set(xlabel="stage", ylabel="order", yticks=range(0, 23, 4))
    for j, name in enumerate(("erk10", "erk16", "erk30")):
        ax = fig.add_subplot(g[1, j])
        own, com, s, p = panel(ax, name, 4.5 if s < 50 else 4)
        ax.set_xlabel("stage")
        ax.yaxis.get_major_locator().set_params(integer=True, nbins=6)
        if j == 0:
            ax.set_ylabel("order")
    L = plt.Line2D
    fig.legend(handles=[L([], [], marker="s", color=ORANGE, linestyle="none", markersize=7, label="the stage alone"),
                        L([], [], marker="o", color=BLUE, linestyle="none", markersize=8, label="its best combination with earlier stages")],
               loc="upper left", bbox_to_anchor=(0.0, 0.918), ncol=2, handletextpad=0.2)
    head(fig, "Single stages stay at low order; combinations of stages reach order p − 1", "Explicit methods. Gray lines: what is gained by combining. Stage 1 is exact and not shown.")
    save(fig, "f04_orders")
