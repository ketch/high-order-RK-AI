"""f08: stages with equal nodes, counted from both ends of the method."""
import numpy as np

from common import names, structure
from figstyle import *

N = 63  # columns on the left; the right side has M columns
M = 33


def place(i, s, X):
    """Column of stage i (1-based): split in the middle if all stages fit, otherwise i <= N on the left, i' = s+1-i <= M on the right, None between."""
    if s <= N + M:
        return i if i <= (s + 1) // 2 else X - (s - i)
    return i if i <= N else (X - (s - i) if s + 1 - i <= M else None)

if __name__ == "__main__":
    ms = names("explicit", 9)
    fig, ax = plt.subplots(figsize=(10, 9.0))
    fig.subplots_adjust(left=0.085, right=0.985, top=0.825, bottom=0.07)
    X = N + M + 3
    for a, b in ((3.5, 5.5), (X - 4.5, X - 2.5)):
        ax.axvspan(a, b, color="#e3eefb", linewidth=0, zorder=0)
    missing = []
    for y, n in enumerate(ms):
        D = structure(n)
        s, c = D["stages"], D["c"]
        pos = [place(i, s, X) for i in range(1, s + 1)]  # i from the left; i' = s+1-i from the right
        assert len(set(q for q in pos if q)) == sum(1 for q in pos if q)
        ax.plot([q for q in pos if q], [y] * sum(1 for q in pos if q), ".", color="#bdbdbd", markersize=3.5, zorder=1)
        hidden = [i for q, i in zip(pos, range(1, s + 1)) if q is None]
        done = set()
        for i in range(s):
            grp = [j for j in range(s) if abs(c[i] - c[j]) < 1e-13]
            if len(grp) > 1 and i not in done:
                done |= set(grp)
                assert not set(j + 1 for j in grp) & set(hidden), (n, grp)
                for i1, i2 in zip(grp, grp[1:]):
                    q1, q2 = pos[i1], pos[i2]
                    col = BLUE if (i1, i2) in ((3, 4), (s - 5, s - 4)) else INK
                    if q2 == q1 + 1:
                        ax.plot([q1, q2], [y, y], color=col, linewidth=5.5, solid_capstyle="round", zorder=4)
                    else:
                        u = np.linspace(0, np.pi, 40)
                        ax.plot((q1 + q2) / 2 - (q2 - q1) / 2 * np.cos(u), y - 0.42 * np.sin(u), color=INK, linewidth=1.1, zorder=3)
                        ax.plot([q1, q2], [y, y], "o", color=INK, markersize=4, zorder=3)
        for k, key, (u, v) in ((0, "F", (3, 4)), (1, "Fh", (s - 5, s - 4))):  # the lemma, and the remaining cases
            d, same = len(D[key][4]), abs(c[u] - c[v]) < 1e-13
            assert d in (3, 4) and (same or d == 4), (n, key, d)
            if not same:
                ax.plot([pos[u], pos[v]], [y, y], "o", markerfacecolor="white", markeredgecolor=ORANGE, markeredgewidth=1.5, markersize=5, zorder=4)
                missing.append((key, D["order"]))
            print(n, key, "dim", d, "equal", same)
    ax.set_yticks(range(len(ms)), [f"{structure(n)['order']}, {structure(n)['stages']}" for n in ms], fontsize=10.5)
    ax.invert_yaxis()
    ax.set(xlim=(0, X + 1), ylim=(len(ms) - 0.4, -0.6))
    ticks = [(1, "1"), (4.5, "4, 5")] + [(i, str(i)) for i in range(10, N + 1, 10)] + [(X - i + 1, str(i) + "′") for i in (10, 20, 30)] + [(X - 3.5, "5′, 4′")]
    ax.set_xticks([t[0] for t in ticks], [t[1] for t in ticks])
    ax.set_xlabel(" ")
    ax.text(N / 2 / (X + 1), -0.045, "stage, counted from the start", transform=ax.transAxes, ha="center", va="top", fontsize=12)
    ax.text(1 - (M / 2 + 1) / (X + 1), -0.045, "counted from the end", transform=ax.transAxes, ha="center", va="top", fontsize=12)
    ax.set_ylabel("order, stages")
    clean(ax, grid=False)
    L = plt.Line2D
    fig.legend(handles=[L([], [], color=BLUE, linewidth=5.5, solid_capstyle="round", label="equal nodes at 4, 5 or 5′, 4′"), L([], [], color=INK, linewidth=5.5, solid_capstyle="round", label="other equal nodes (arcs: not adjacent)"),
                        L([], [], marker="o", markerfacecolor="white", markeredgecolor=ORANGE, markeredgewidth=1.6, linestyle="none", label="nodes 4, 5 differ")],
               loc="upper left", bbox_to_anchor=(0.0, 0.9), ncol=3, fontsize=11)
    assert missing == [("F", p) for p in (9, 10, 20, 21)], missing  # the title and the caption name them
    head(fig, "Stages 4 and 5 from the end always have equal nodes; from the start, with four exceptions",
         "Explicit methods, one row each. Joined stages have the same node $c_i$. Small dots: other stages.\nMiddle stages of the longest methods are left out; none of them has the same node as another stage.")
    save(fig, "f08_equal_nodes")
