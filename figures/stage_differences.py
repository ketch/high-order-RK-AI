"""Plot of the first differences of the bounds in stage_bounds.svg.

Run from any directory: python3 figures/stage_differences.py
Writes figures/stage_differences.svg. For each curve s(p) of stage_bounds.svg it shows s(p) - s(p-1).
The data are read by stage_bounds.py (from README.md), so rerun this script whenever they change.
The top axis gives the number of new order conditions at order p (rooted trees with p vertices).
"""
from order_conditions import trees
from stage_bounds import (AQUA, BLUE, GRID, MUTED, ORANGE, best, conditions_axis, dot, exact, here, line, lower, numerical,
                          orders, plt, proved, tight)


def diff(s):
    return {p: s[p] - s[p - 1] for p in orders[1:] if p in s}  # the exact curve may end before the others


d_lower, d_best, d_exact = diff(lower), diff(best), diff(exact)
P = orders[1:]
first = min(numerical, default=orders[-1] + 1)
num = [p for p in P if first - 1 <= p <= max(numerical, default=0) + 1]
assert all(d_exact[p] == d_best[p] for p in P if p < first)

fig, ax = plt.subplots(figsize=(8, 4.6), facecolor="white")
# Differences of the exact curve only where both orders have an exact method of their own (no inherited value):
# at order 32 the bound 122 comes from the order-33 method, so the curve has a gap there.
PE = sorted(p for p in d_exact if p in proved and p - 1 in proved)
PE_line = [q for p in PE for q in ([p - 0.5] if p - 1 not in PE and p - 1 > PE[0] else []) + [p]]
ax.plot(PE_line, [d_exact[p] if p in d_exact else float('nan') for p in PE_line], color=ORANGE, zorder=3, **line)
if num:
    ax.plot(num, [d_best[p] for p in num], color=AQUA, zorder=3, **line)
ax.plot(P, [d_lower[p] for p in P], color=BLUE, zorder=4, **line)
ax.plot(PE, [d_exact[p] for p in PE], "s", color=ORANGE, zorder=5, **(dot | {"markersize": 9}))  # larger: visible where curves coincide
if num:
    ax.plot(num[1:], [d_best[p] for p in num[1:]], "o", color=AQUA, zorder=6, **dot)
ax.plot([p for p in P if p > tight], [d_lower[p] for p in P if p > tight], "D", color=BLUE, zorder=6, **(dot | {"markersize": 5}))

ax.annotate(f"all curves coincide\nup to order {tight}", (tight, d_best[tight]), (-30, 40), textcoords="offset points",
            ha="right", va="bottom", color=MUTED, arrowprops=dict(arrowstyle="-", color=MUTED, linewidth=1, shrinkB=5))
white = dict(markeredgecolor="white", linewidth=2)
handles = [plt.Line2D([], [], color=ORANGE, marker="s", label="upper bound, exact methods", **white),
           plt.Line2D([], [], color=BLUE, marker="D", markersize=5, label="lower bound", **white)]
if num:
    handles.insert(1, plt.Line2D([], [], color=AQUA, marker="o", label="best numerical methods (existence not proved)", **white))
ax.legend(handles=handles,
          loc="upper left", fontsize=10, facecolor="white", edgecolor="none", framealpha=1)
top = max(max(d.values()) for d in (d_lower, d_best, d_exact))
ax.set_xlabel("order p")
ax.set_ylabel("increase in stages from order p−1 to p")
ax.set_title("Additional stages for each order, explicit Runge–Kutta methods", loc="left", fontsize=13, pad=10)
ax.set_xlim(1.5, orders[-1] + 0.7)
ax.set_ylim(0, top + 1)
ax.set_xticks([2] + list(range(5, orders[-1] + 1, 5)))
conditions_axis(ax, [2] + list(range(5, orders[-1] + 1, 5)), trees,
                "new order conditions at order p (rooted trees with p vertices)")
ax.set_yticks(range(0, top + 1, 2))
ax.grid(color=GRID, linewidth=1)
ax.set_axisbelow(True)
ax.spines[["top", "right"]].set_visible(False)
ax.tick_params(length=0)
fig.tight_layout()
fig.savefig(here / "stage_differences.svg", metadata={"Date": None, "Creator": None})
for name, d in (("lower", d_lower), ("best", d_best), ("exact", d_exact)):
    print(name, list(d.values()))
