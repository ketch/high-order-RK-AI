"""Plot of the bounds on the number of stages of explicit Runge-Kutta methods.

Run from any directory: python3 figures/stage_bounds.py
Writes figures/stage_bounds.svg. The lower bounds, the best known methods and the exact
methods are read from two tables in README.md, so rerun this script whenever they change.
The top axis gives the number of order conditions (rooted trees with at most p vertices, order_conditions.py).
"""
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from order_conditions import count

here = Path(__file__).resolve().parent

# Orders 1 to 8: minimum numbers of stages, classical (stage_bounds.md).
CLASSICAL = {1: 1, 2: 2, 3: 3, 4: 4, 5: 6, 6: 7, 7: 9, 8: 11}

# Exact methods stated by D. K. Zhang (RKResearch, ai-generated/upper-bounds/README.md),
# not checked here, at orders where no other exact method is as good.
# None at present (until 2026-12-08: orders 16 and 17 with 34 and 38 stages).
ZHANG = {}


def construction(p):
    """Stages of the rational methods that exist for every order p >= 3 (FINDINGS 55, 268).

    Count of the proof in realization/nonlinear/PROOF.md (steps 3', 4, 5, 7): a free stage only at the
    triangular fronts. Checked in realization/checks/cgpt_count_bound_a and _b.
    """
    def rho(i):  # least m with m(m+1)/2 >= i
        m = 0
        while m * (m + 1) // 2 < i:
            m += 1
        return m

    def layers(q, k):
        return sum(rho(i) for i in range(q + 1, k + 1)) + rho(k) * (rho(k) - 1) // 2

    def triangular(q, k):  # number of triangular numbers f with q < f < k
        return sum(1 for m in range(1, k) if q < m * (m + 1) // 2 < k)

    def dense(n):
        if n <= 2:
            return n
        k, q = n - 1, (n + 1) // 2 - 1
        return dense(q) + q + 1 + layers(q, k) + triangular(q, k)

    n = (p - 1) // 2
    e = p - n - 2
    return dense(n) + n + 1 + (layers(0, e) + e if e else 0)


assert [construction(p) for p in (12, 20, 30, 40, 60, 100)] == [39, 85, 155, 241, 429, 896]


def read_rows(head, rows, optional=False):
    """Return the cells, without the first column, of some rows of the table that starts with head."""
    lines = (here.parent / "README.md").read_text().splitlines()
    start = [i for i, s in enumerate(lines) if s.startswith(head)]
    if optional and not start:
        return None
    assert len(start) == 1
    cells = [[c.strip() for c in lines[start[0] + k].strip("|").split("|")[1:]] for k in rows]
    assert len({len(r) for r in cells}) == 1
    return cells


def read_table():
    """Return lower bounds, best methods, and the orders whose best method is numerical."""
    cells = read_rows("| explicit, order |", (0, 2, 3))
    orders = [int(c) for c in cells[0]]
    lower = {p: int(re.match(r"\d+", c).group()) for p, c in zip(orders, cells[1])}
    best = {p: int(re.match(r"\d+", c).group()) for p, c in zip(orders, cells[2])}
    numerical = {p for p, c in zip(orders, cells[2]) if c.endswith("*")}
    return lower, best, numerical


lower, best, numerical = read_table()
lower.update(CLASSICAL)
best.update(CLASSICAL)
orders = sorted(best)
assert orders == list(range(1, orders[-1] + 1))

# The table "exact, order" lists exact methods at orders whose best method is numerical; it is absent when there are none.
exact_rows = read_rows("| exact, order |", (0, 2), optional=True)
EXACT = ZHANG | ({int(p): int(s) for p, s in zip(*exact_rows)} if exact_rows else {})
# Numerical orders above the last exact method in README use the count of the general construction (loop below).
assert set(EXACT) <= numerical and all(p > max(EXACT, default=0) for p in numerical - set(EXACT))
proved = {p: s for p, s in best.items() if p not in numerical} | EXACT
for p in range(max(proved) + 1, orders[-1] + 1):
    proved[p] = construction(p)
assert all(proved[p] >= best[p] for p in proved)
# A method of order q also has every lower order.
# Plotted up to the last order with an exact method in README (beyond it only the general construction, far off scale).
exact_orders = range(1, max(set(EXACT) | (set(best) - numerical)) + 1)
exact = {p: min(s for q, s in proved.items() if q >= p) for p in exact_orders}
assert all(lower[p] <= best[p] <= exact[p] for p in exact_orders)

def sci(n):
    """n as an integer below 10^4, else as 'm.m×10^k' in mathtext."""
    if n < 10**4:
        return f"{n}"
    m, k = f"{n:.1e}".split("e")
    return rf"${m}\!\times\!10^{{{int(k)}}}$"


def conditions_axis(ax, ticks, f=count, label="number of order conditions (rooted trees with at most p vertices)"):
    """A row of tick labels along the top edge: f(p) at the orders ticks (same p scale as the bottom axis)."""
    top = ax.secondary_xaxis("top")
    top.set_xticks(ticks, [sci(f(p)) for p in ticks])
    top.tick_params(length=0, labelsize=9, colors=MUTED, pad=2)
    top.spines["top"].set_visible(False)
    top.set_xlabel(label, fontsize=9, color=MUTED, labelpad=4)


INK, MUTED, GRID, AXIS = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11, "svg.hashsalt": "stage_bounds",
                     "axes.edgecolor": AXIS, "text.color": INK, "axes.labelcolor": INK,
                     "xtick.color": MUTED, "ytick.color": MUTED})
fig, ax = plt.subplots(figsize=(8, 5.2), facecolor="white")

lo = [lower[p] for p in orders]
up = [best[p] for p in orders]
ax.fill_between(orders, lo, up, color=BLUE, alpha=0.14, linewidth=0)
ax.fill_between(list(exact), [best[p] for p in exact], list(exact.values()), color=ORANGE, alpha=0.14, linewidth=0)

line = dict(linewidth=2, solid_capstyle="round", solid_joinstyle="round")
num = [p for p in orders if numerical and min(numerical) - 1 <= p <= max(numerical) + 1]  # exact methods take over after the last numerical order
ax.plot(list(exact), list(exact.values()), color=ORANGE, zorder=3, **line)
if num:
    ax.plot(num, [best[p] for p in num], color=AQUA, zorder=3, **line)
ax.plot(orders, lo, color=BLUE, zorder=4, **line)

dot = dict(linestyle="none", markersize=6, markeredgewidth=1, markeredgecolor="white")
own = sorted(p for p in exact if proved.get(p) == exact[p] and p not in ZHANG)
ax.plot(own, [exact[p] for p in own], "s", color=ORANGE, zorder=5, **dot)
hollow = dict(linestyle="none", markersize=5.5, markerfacecolor="white", markeredgecolor=ORANGE, markeredgewidth=1.6)
quoted = sorted(p for p in ZHANG if ZHANG[p] == exact[p])
ax.plot(quoted, [exact[p] for p in quoted], "s", zorder=5, **hollow)
if numerical:
    ax.plot(sorted(numerical), [best[p] for p in sorted(numerical)], "o", color=AQUA, zorder=5, **dot)

last = orders[-1]
tight = max(p for p in orders if lower[p] == best[p])
ax.annotate(f"minimum known\nup to order {tight}", (tight, best[tight]), (-14, 34), textcoords="offset points",
            ha="right", va="bottom", color=MUTED, arrowprops=dict(arrowstyle="-", color=MUTED, linewidth=1, shrinkB=5))

handles = [plt.Line2D([], [], color=ORANGE, marker="s", markeredgecolor="white", linewidth=2, label="upper bound, exact methods"),
           plt.Line2D([], [], color=BLUE, linewidth=2, label="lower bound")]
if numerical:
    handles.insert(1, plt.Line2D([], [], color=AQUA, marker="o", markeredgecolor="white", linewidth=2,
                                 label="best numerical methods (existence not proved)"))
if quoted:
    handles.insert(1, plt.Line2D([], [], marker="s", label="exact methods stated by D. K. Zhang, not checked here", **hollow))
ax.legend(handles=handles, loc="upper left", fontsize=10, facecolor="white", edgecolor="none", framealpha=1)

ax.set_xlabel("order p")
ax.set_ylabel("number of stages")
ax.set_title("Stages needed by explicit Runge–Kutta methods", loc="left", fontsize=13, pad=10)
ax.set_xlim(0.5, last + 0.7)
ax.set_ylim(0, 1.1 * max(max(exact.values()), best[last]))
ax.set_xticks([1] + list(range(5, last + 1, 5)))
conditions_axis(ax, [1] + list(range(5, last + 1, 5)))
ax.grid(color=GRID, linewidth=1)
ax.set_axisbelow(True)
ax.spines[["top", "right"]].set_visible(False)
ax.tick_params(length=0)
fig.tight_layout()
fig.savefig(here / "stage_bounds.svg", metadata={"Date": None, "Creator": None})
print("exact:", exact)
print("numerical:", {p: best[p] for p in sorted(numerical)})
