"""f06: stages above the lower bound, split at the middle cut; explicit order p above DIRK order p + 2."""
from common import BEST, LOWER, METHODS, structure
from figstyle import *


def least(k, dirk):
    """Lower bound for dim F_k, k <= p/2 (short_proofs.tex): k-1 for k <= 4, 2k-5 for k >= 5; DIRK: k-1 in place of k (realization/dirk/lower/NOTES.md)."""
    k -= dirk
    return max(0, k - 1) if k <= 4 else 2 * k - 5


def excess(name):
    """s - (lower bound) = excess of dim F_k + excess of dim Fh_(p-1-k) + stages not used at this cut, k = floor(p/2)."""
    kind, p, s, _ = METHODS[name]
    D, dirk, q = structure(name), kind == "DIRK", p // 2
    d, dh = len(D["F"][q]), len(D["Fh"][p - 1 - q])
    col, row = d - least(q, dirk), dh - least(p - 1 - q, dirk)
    rest = s - (q + 1) - d - dh - p % 2
    assert min(col, row, rest) >= 0 and col + row + rest == s - LOWER[kind][p], name
    return col, row, rest


if __name__ == "__main__":
    fig, axes = plt.subplots(2, 1, figsize=(10, 8), gridspec_kw=dict(height_ratios=[45, 12], left=0.075, right=0.985, top=0.81, bottom=0.085, hspace=0.42))
    for ax, kind, shift, top in zip(axes, ("explicit", "DIRK"), (0, 2), (45, 12)):
        for n in [n for n in METHODS if METHODS[n][0] == kind and METHODS[n][1] >= 11]:
            p, s = METHODS[n][1:3]
            parts = excess(n)
            print(n, s, LOWER[kind][p], parts)
            base = 0
            for h, c in zip(parts, (BLUE, ORANGE, "#8f8f8f")):
                ax.bar(p - shift, h, 0.74, bottom=base, color=c, edgecolor="white", linewidth=1.2)
                base += h
            ax.text(p - shift, base + 0.4, str(base), ha="center", va="bottom", fontsize=11.5)
        ps = [p for p in range(11, 32)] if kind == "explicit" else list(range(14, 22))
        ax.set_xticks([p - shift for p in ps], [f"{p}" + (f"\n{BEST[kind][p]}" if p in BEST[kind] else "") for p in ps], fontsize=10.5)
        ax.set(xlim=(10.4, 31.6), ylim=(0, top))
        ax.set_yticks(range(0, top, 10 if top > 20 else 5))
        clean(ax)
        ax.grid(False, axis="x")
    axes[0].set_ylabel("stages above the lower bound")
    axes[0].set_title("explicit methods, order p")
    axes[1].set_title("DIRK methods, order p + 2 below explicit order p")
    for ax in axes:
        ax.text(-0.005, -0.028 * 45 / (45 if ax is axes[0] else 12), "order\nstages", transform=ax.transAxes, ha="right", va="top", fontsize=10.5, color=MUTED, linespacing=1.2)
    R = plt.Rectangle
    fig.legend(handles=[R((0, 0), 1, 1, color=BLUE, label="columns: dim $F_k$ above its proven minimum"), R((0, 0), 1, 1, color=ORANGE, label="rows: dim $\\hat{F}_{p-1-k}$ above its minimum"),
                        R((0, 0), 1, 1, color="#8f8f8f", label="neither")], loc="upper left", bbox_to_anchor=(0.0, 0.915), ncol=3, fontsize=11, columnspacing=1.3, handlelength=1.2)
    head(fig, "Stages above the lower bound: none up to order 13, from order 17 on at both ends", "Best known methods, split at the middle cut k = ⌊p/2⌋. Title: explicit methods (DIRK: 15 and 19).")
    save(fig, "f06_excess")
