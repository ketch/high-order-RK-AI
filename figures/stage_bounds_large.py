"""Plot of the bounds on the number of stages of explicit Runge-Kutta methods up to order 100.

Run from any directory: python3 figures/stage_bounds_large.py
Writes figures/stage_bounds_large.svg. Known methods are read from README.md (see stage_bounds.py),
lower bounds from lower_bounds.txt. The top axis gives the number of order conditions
(rooted trees with at most p vertices, order_conditions.py).
"""
from stage_bounds import AQUA, BLUE, GRID, ORANGE, best, conditions_axis, construction, here, line, lower, numerical, plt, proved

PMAX = 100
low = {p: s for p, s in lower.items() if p < 12}
for row in (here / "lower_bounds.txt").read_text().splitlines():
    if not row.startswith("#"):
        p, s = map(int, row.split())
        low[p] = s
assert sorted(low) == list(range(1, PMAX + 1))
assert all(low[p] == lower[p] for p in lower)

# Exact methods above the orders of the README table (stage_bounds.md): order 50 with 266 stages (FINDINGS 263),
# order 60 with 348 stages (FINDINGS 264) and order 100 with 769 stages (FINDINGS 267).
BEYOND = {50: 266, 60: 348, 100: 769}
assert min(BEYOND) > max(proved) and all(s < construction(p) for p, s in BEYOND.items())

# Best upper bound: known exact methods, then the count of the construction for every order.
# A method of order q also has every lower order.
count = {p: BEYOND.get(p, proved.get(p, construction(p) if p >= 3 else p)) for p in range(1, PMAX + 1)}
up = {p: min(s for q, s in count.items() if q >= p) for p in count}

# Theorems for every p: lower bound realization/superlinear/PROOF.md (FINDINGS 50); upper bound realization/nonlinear/PROOF.md (FINDINGS 55, 268).
upper_formula = {p: 2 / 3 * p**1.5 + 3 * p for p in range(3, PMAX + 1)}
lower_formula = {p: 2 / 3 * (p // 2 - 3)**1.5 - (p // 2) / 2 for p in range(6, PMAX + 1)}
lower_formula = {p: s for p, s in lower_formula.items() if s >= 0}
assert all(lower_formula[p] <= low[p] for p in lower_formula)
assert all(low[p] <= up[p] for p in up)
assert all(up[p] <= upper_formula[p] for p in upper_formula)
assert all(best[p] <= upper_formula[p] for p in best if p >= 3)

fig, ax = plt.subplots(figsize=(8, 5.2), facecolor="white")
known = sorted(p for p in best if numerical and min(numerical) - 1 <= p <= max(numerical))
P = sorted(up)
dashed = dict(linewidth=1.5, linestyle=(0, (4, 3)))
ax.fill_between(P, [low[p] for p in P], [up[p] for p in P], color=BLUE, alpha=0.14, linewidth=0)
ax.plot(list(upper_formula), list(upper_formula.values()), color=ORANGE,
        label=r"upper bound for every $p \geq 3$:  $\frac{2}{3}p^{3/2}+3p$", **dashed)
ax.plot(P, [up[p] for p in P], color=ORANGE, label="best upper bound, exact methods", **line)
if known:
    ax.plot(known, [best[p] for p in known], color=AQUA, label=f"best numerical methods, orders {min(numerical)} to {known[-1]}", **line)
ax.plot(P, [low[p] for p in P], color=BLUE, label="best lower bound", **line)
ax.plot(list(lower_formula), list(lower_formula.values()), color=BLUE,
        label=r"lower bound for every $p \geq 6$:  $\frac{2}{3}(q-3)^{3/2}-\frac{q}{2}$,  $q=\lfloor p/2\rfloor$", **dashed)
ax.legend(loc="upper left", fontsize=10, facecolor="white", edgecolor="none", framealpha=1)
ax.set_xlabel("order p")
ax.set_ylabel("number of stages")
ax.set_title("Explicit Runge–Kutta methods up to order 100", loc="left", fontsize=13, pad=10)
ax.set_xlim(0, PMAX + 1)
ax.set_ylim(0, 1150)
ax.set_xticks(range(0, PMAX + 1, 20))
conditions_axis(ax, list(range(20, PMAX + 1, 20)))
ax.grid(color=GRID, linewidth=1)
ax.set_axisbelow(True)
ax.spines[["top", "right"]].set_visible(False)
ax.tick_params(length=0)
fig.tight_layout()
fig.savefig(here / "stage_bounds_large.svg", metadata={"Date": None, "Creator": None})
print({p: (low[p], round(lower_formula[p], 1), up[p], round(upper_formula[p], 1)) for p in (30, 42, 43, 44, 50, 51, 52, 60, 61, 91, 92, 100)})
