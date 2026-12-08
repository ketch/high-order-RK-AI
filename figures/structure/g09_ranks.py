"""g09: number of independent combinations of the first m stages that the rest of the method uses."""
import numpy as np

from rkstruct import BITS, MINGAP, ONE, Method, flt, structure
from style import *


def rank(V, tol):
    """Rank by elimination with complete pivoting, rows scaled to largest entry 1; also smallest accepted, largest rejected pivot."""
    V = np.array(V)
    for i in range(V.shape[0]):
        m = max(abs(x) for x in V[i])
        if m > tol:
            V[i] = (V[i] << BITS) // m
    r, small = 0, ONE
    while V.shape[0] and V.shape[1]:
        i, j = divmod(int(np.argmax(np.abs(V))), V.shape[1])
        x = V[i, j]
        if abs(x) <= tol:
            return r, flt(small), flt(abs(x))
        small, r = min(small, abs(x)), r + 1
        row, col = (V[i] << BITS) // x, np.delete(V[:, j], i)
        V = np.delete(V, i, 0)
        on = [k for k in range(len(col)) if col[k]]
        if on:
            V[on] = V[on] - ((col[on][:, None] * row[None, :]) >> BITS)
        V = np.delete(V, j, 1)
    return r, flt(small), 0.0


def profile(M):
    Ab = np.concatenate([M.A, M.b[None, :]], axis=0)
    out, gap = [], np.inf
    for m in range(1, M.s + 1):
        r, small, large = rank(Ab[m:, :m], ONE // 10 ** int(0.4 * M.digits))
        gap = min(gap, small / max(large, 1e-300))
        out.append(r)
    assert gap > MINGAP, (M.name, gap)
    return out, gap


if __name__ == "__main__":
    names = ("erk10", "erk16", "dirk21", "erk23", "erk28", "erk31")
    fig, axes = plt.subplots(2, 3, figsize=(15, 8.4), gridspec_kw=dict(wspace=0.13, hspace=0.36, left=0.045, right=0.99, top=0.835, bottom=0.07))
    for ax, name in zip(axes.flat, names):
        M, D = Method(name), structure(name)
        s = M.s
        r, gap = profile(M)
        m = np.arange(1, s + 1)
        ax.plot(m, np.minimum(m, s + 1 - m), color=AXIS, linewidth=1.5)
        for i in D["zero_weights"]:
            ax.axvspan(i + 0.5, i + 1.5, color=GRID, alpha=0.6, linewidth=0)
        ax.plot(m, r, color=BLUE, linewidth=2, marker="o", markersize=4 if s < 50 else 3)
        low = [k for k in range(1, s - 1) if r[k] < max(r[:k]) and r[k] < max(r[k + 1:])]
        if low and s > 40:
            k = min((k for k in low if k > 10), key=lambda k: r[k])
            ax.annotate(f"{r[k]} combinations\nafter stage {k + 1}", (k + 1, r[k]), (k + 1 + 0.07 * s, 0.35 * r[k]), fontsize=10, va="center",
                        arrowprops=dict(arrowstyle="-", color=MUTED, linewidth=1))
        ax.set_ylim(0, 1.15 * max(min(x, s + 1 - x) for x in m))
        ax.set_xlim(0, s + 1)
        ax.set_xticks([1] + (list(range(5, s + 1, 5)) if s < 50 else list(range(10, s + 1, 10 if s < 80 else 20))))
        ax.yaxis.get_major_locator().set_params(integer=True)
        ax.set_title(f"order {M.p}, {s} stages" + (" (DIRK)" if M.kind == "DIRK" else ""))
        clean(ax)
        print(f"{name}: gap {gap:.0e}; ranks", r)
    for ax in axes[1]:
        ax.set_xlabel("number m of stages evaluated")
    for ax in axes[:, 0]:
        ax.set_ylabel("rank")
    L = plt.Line2D
    fig.legend(handles=[L([], [], color=BLUE, marker="o", markersize=4, linewidth=2, label="rank of the block of A and b with rows > m, columns ≤ m"),
                        L([], [], color=AXIS, linewidth=1.5, label="largest possible rank, min(m, s+1−m)"),
                        plt.Rectangle((0, 0), 1, 1, color=GRID, label="stages with weight zero")], loc="upper left", bbox_to_anchor=(0.003, 0.925), ncol=3, fontsize=10.5)
    title(fig, "How many combinations of the first m stages the rest of the method uses",
          "The later stages and the result depend on the first m stage derivatives only through this number of linear combinations (and the initial value).")
    save(fig, "g09_ranks")
