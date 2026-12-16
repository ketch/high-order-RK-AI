"""f06: stages above the bound of the middle cut, split there; explicit order p above DIRK order p + 2; the current lower bounds marked."""
from common import BEST, LOWER, METHODS, structure
from figstyle import *


def least(k, dirk):
    """Lower bound for dim F_k, k <= p/2 (short_proofs.tex): k-1 for k <= 4, 2k-5 for k >= 5; DIRK: k-1 in place of k (realization/dirk/lower/NOTES.md)."""
    k -= dirk
    return max(0, k - 1) if k <= 4 else 2 * k - 5


def cut_bound(p, dirk):
    """The bound of the middle cut k = floor(p/2) with the minima least(): (k+1) + least(k) + least(p-1-k) + (p mod 2)."""
    q = p // 2
    return q + 1 + least(q, dirk) + least(p - 1 - q, dirk) + p % 2


def excess(name):
    """s - cut_bound = excess of dim F_k + excess of dim Fh_(p-1-k) + stages not used at this cut, k = floor(p/2);
    and README lower bound - cut_bound (> 0 where later results raised the bound)."""
    kind, p, s, _ = METHODS[name]
    D, dirk, q = structure(name), kind == "DIRK", p // 2
    d, dh = len(D["F"][q]), len(D["Fh"][p - 1 - q])
    col, row = d - least(q, dirk), dh - least(p - 1 - q, dirk)
    rest = s - (q + 1) - d - dh - p % 2
    lift = LOWER[kind][p] - cut_bound(p, dirk)
    assert min(col, row, rest, lift) >= 0 and col + row + rest == s - cut_bound(p, dirk) and lift <= col + row + rest, name
    return col, row, rest, lift


if __name__ == "__main__":
    pe = sorted(p for k, p, _, _ in METHODS.values() if k == "explicit" and p >= 8)
    pd = sorted(p for k, p, _, _ in METHODS.values() if k == "DIRK")
    lo, hi = pe[0] - 0.6, pe[-1] + 0.6
    for kind, zero, both in (("explicit", (11, 13), 17), ("DIRK", (14, 15), 19)):  # the title: no excess exactly at orders zero[0]..zero[1]
        E = {p: excess(n)[:3] for n, (k, p, _, _) in METHODS.items() if k == kind and p >= 8}
        assert all((sum(e) == 0) == (zero[0] <= p <= zero[1]) and (min(e[:2]) > 0) == (p >= both) for p, e in E.items()), kind
    fig, axes = plt.subplots(2, 1, figsize=(10, 8.8), gridspec_kw=dict(height_ratios=[55, 12], left=0.075, right=0.985, top=0.765, bottom=0.075, hspace=0.42))
    for ax, kind, shift, top, ps in zip(axes, ("explicit", "DIRK"), (0, 2), (55, 12), (pe, pd)):
        for n in [n for n in METHODS if METHODS[n][0] == kind and METHODS[n][1] >= 8]:
            p, s = METHODS[n][1:3]
            *parts, lift = excess(n)
            print(n, s, "cut bound", cut_bound(p, kind == "DIRK"), "README", LOWER[kind][p], parts, "lift", lift)
            base = 0
            for h, c in zip(parts, (BLUE, ORANGE, "#8f8f8f")):
                ax.bar(p - shift, h, 0.74, bottom=base, color=c, edgecolor="white", linewidth=1.2)
                base += h
            if lift:
                ax.plot([p - shift - 0.43, p - shift + 0.43], [lift, lift], color=INK, linewidth=2.2, solid_capstyle="butt", zorder=5)
            ax.text(p - shift, base + 0.4, str(base), ha="center", va="bottom", fontsize=10.5)
        ax.set_xticks([p - shift for p in ps], [f"{p}" + (f"\n{BEST[kind][p]}" if p in BEST[kind] else "") for p in ps], fontsize=9.5)
        ax.set(xlim=(lo, hi), ylim=(0, top))
        ax.set_yticks(range(0, top, 10 if top > 20 else 5))
        clean(ax)
        ax.grid(False, axis="x")
    axes[0].set_ylabel("stages above the bound of the cut")
    axes[0].set_title("explicit methods, order p")
    axes[1].set_title("DIRK methods, order p + 2 below explicit order p")
    for ax in axes:
        ax.text(-0.005, -0.028 * 55 / (55 if ax is axes[0] else 12), "order\nstages", transform=ax.transAxes, ha="right", va="top", fontsize=10.5, color=MUTED, linespacing=1.2)
    R = plt.Rectangle
    fig.legend(handles=[R((0, 0), 1, 1, color=BLUE, label="columns: dim $F_k$ above $\\max(k-1, 2k-5)$"), R((0, 0), 1, 1, color=ORANGE, label="rows: dim $\\hat{F}_{p-1-k}$ above its minimum"),
                        R((0, 0), 1, 1, color="#8f8f8f", label="neither"),
                        plt.Line2D([], [], color=INK, linewidth=2.2, label="best lower bound known (main README)")],
               loc="upper left", bbox_to_anchor=(0.0, 0.885), ncol=2, fontsize=11, columnspacing=1.3, handlelength=1.4)
    head(fig, "Excess over the middle-cut bound: none at orders 11–13; columns and rows from 17 on",
         "Best known methods, split at k = ⌊p/2⌋. Title: explicit methods (DIRK: 14–15, from 19). Black line: the best\nlower bound known; the stages below it are needed by later proofs, those above it are not known to be needed.")
    save(fig, "f06_excess")
