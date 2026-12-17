"""Draws assets/figures/before_after.svg: the bounds on the number of stages of explicit Runge-Kutta methods of
orders 1 to 40, as known just before November 2026 and now.

Both states are computed from the dated record of results in figures/history/ (events.csv, formulas.csv) with the
function known_state of figures/history/make_animation.py, which the history animation uses. events.csv lists the
results stated by a formula only up to order 31, so above that the "before" bounds are the formulas of formulas.csv
that held at that date (Butcher 1975 and 1985 below, Verner 1978 above). The current state is
checked against docs/_data/bounds.json (written by build_data.py from README.md), and the script stops if they
differ. Run from anywhere: python3 docs/tools/draw_before_after.py
"""
import json
import math
import sys
from datetime import datetime
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "figures" / "history"))
import make_animation as m  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

OUT = ROOT / "docs" / "assets" / "figures" / "before_after.svg"
PMAX = 40
BEFORE = datetime(2026, 11, 1, 0, 0, tzinfo=m.TZ)  # before the first result of November 2026
INK, MUTED, GRID, AXIS = m.INK, m.MUTED, m.GRID, m.AXIS
BLUE, ORANGE, AQUA = m.BLUE, m.ORANGE, m.AQUA


def fail(msg):
    raise SystemExit("draw_before_after.py: " + msg)


class Bounds:
    """lower, exact, best: dicts over orders 1..PMAX; numerical: orders whose best method is numerical; tight: the
    largest order up to which lower == best."""

    def __init__(self, lower, exact, best, numerical):
        self.lower, self.exact, self.best, self.numerical = lower, exact, best, numerical
        self.tight = 0
        for p in range(1, PMAX + 1):
            if lower[p] != best[p]:
                break
            self.tight = p


def state(events, formulas, t):
    last = m.known_state(events, formulas, t).last
    upto = max(min(PMAX, 31), last) if last < PMAX else PMAX
    st = m.known_state(events, formulas, t, extend=[(datetime(1900, 1, 1, tzinfo=m.TZ), upto)])
    shown = [x for x in st.formulas]
    lower, exact, best = {}, {}, {}
    for p in range(1, PMAX + 1):
        lo = [x(p) for x in shown if x.kind == "lower" and x.p_from <= p <= x.p_to]
        up = [x(p) for x in shown if x.kind == "upper" and x.p_from <= p <= x.p_to]
        if p <= upto:
            lower[p], exact[p], best[p] = st.lower[p], st.exact[p], st.best[p]
            if lo and max(lo) > lower[p] + 1e-9 or up and min(up) < exact[p] - 1e-9:
                fail(f"order {p}: the formulas at {t} give better bounds than events.csv")
        else:
            if not lo or not up:
                fail(f"order {p}: no formula for the bounds at {t}")
            lower[p], exact[p] = math.ceil(max(lo) - 1e-9), math.floor(min(up) + 1e-9)
            best[p] = exact[p]
    st = Bounds(lower, exact, best, [p for p in st.numerical if p <= PMAX])
    # Orders whose best exact method is a specific method (of that or a higher order), not a general construction.
    specific = {}
    for e in events:
        if e.time <= t and e.kind == "exact_method" and not e.general and e.order is not None:
            specific[e.order] = min(specific.get(e.order, e.stages), e.stages)
    spec = [p for p in range(1, PMAX + 1)
            if min((s for q, s in specific.items() if q >= p), default=None) == st.exact.get(p)]
    return st, spec


def panel(ax, st, spec, title, ytop):
    orders = list(range(1, PMAX + 1))
    lo = [st.lower[p] for p in orders]
    ex = [st.exact[p] for p in orders]
    ax.fill_between(orders, lo, ex, color=BLUE, alpha=0.14, linewidth=0)
    gen = [p for p in orders if p not in spec]
    last_spec = max(spec)
    ax.plot([p for p in orders if p <= last_spec], [st.exact[p] for p in orders if p <= last_spec], color=ORANGE,
            zorder=3, **m.LINE)
    if gen:
        g = [last_spec] + gen
        ax.plot(g, [st.exact[p] for p in g], color=ORANGE, zorder=3, **m.DASHED)
    ax.plot(spec, [st.exact[p] for p in spec], "s", color=ORANGE, zorder=5, **dict(m.DOT, markersize=4.5))
    ax.plot(orders, lo, color=BLUE, zorder=4, **m.LINE)
    num = [p for p in st.numerical if p <= PMAX]
    if num:
        ax.plot(num, [st.best[p] for p in num], "o", color=AQUA, zorder=6, **m.DOT)
    tight = st.tight
    ax.annotate(f"minimum known\nup to order {tight}", (tight, st.exact[tight]), (4, 70), textcoords="offset points",
                ha="center", va="bottom", color=MUTED, fontsize=10,
                arrowprops=dict(arrowstyle="-", color=MUTED, linewidth=1, shrinkB=5))
    close = st.exact[PMAX] - st.lower[PMAX] < 0.05 * ytop
    for v, dy in ((st.exact[PMAX], 6 if close else 0), (st.lower[PMAX], -6 if close else 0)):
        ax.annotate(str(v), (PMAX, v), (7, dy), textcoords="offset points", va="center", ha="left", color=INK,
                    fontsize=10)
    ax.set_title(title, loc="left", fontsize=12, pad=8)
    ax.set_xlim(0.5, PMAX * 1.11)
    ax.set_xticks([1] + list(range(5, PMAX + 1, 5)))
    ax.set_xlabel("order p")
    ax.grid(color=GRID, linewidth=1)
    ax.set_axisbelow(True)
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(length=0)
    return gen, num


def main():
    events, formulas = m.read_events(), m.read_formulas()
    data = json.loads((ROOT / "docs" / "_data" / "bounds.json").read_text())
    as_of = data["as_of"]
    now = datetime.fromisoformat(as_of).replace(hour=23, minute=59, tzinfo=m.TZ)
    before, spec_b = state(events, formulas, BEFORE)
    after, spec_a = state(events, formulas, now)
    for r in data["explicit"]:
        p = r["p"]
        if p <= PMAX and (after.lower[p], after.exact[p]) != (r["lower"], r["upper"]):
            fail(f"order {p}: history data give {after.lower[p]}, {after.exact[p]}; bounds.json {r['lower']}, "
                 f"{r['upper']}")
    if after.numerical and min(after.numerical) <= PMAX:
        fail(f"numerical best methods now at orders {after.numerical}: the figure does not show them")

    plt.rcParams.update({"svg.hashsalt": "before_after"})
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(10, 4.4), sharey=True, facecolor="white")
    ytop = 1.1 * before.exact[PMAX]
    gen, num = panel(a1, before, spec_b, "Before November 2026", ytop)
    gen2, _ = panel(a2, after, spec_a, f"Now (data as of {as_of})", ytop)
    if gen2:
        fail(f"orders {gen2} have no specific method now; the legend assumes none")
    a1.set_ylabel("number of stages")
    a1.set_ylim(0, ytop)
    handles = [plt.Line2D([], [], color=ORANGE, marker="s", markeredgecolor="white", linewidth=2,
                          label="best method (exact, or existence proved)"),
               plt.Line2D([], [], color=ORANGE, label="general construction for every order", **m.DASHED),
               plt.Line2D([], [], color=BLUE, linewidth=2, label="lower bound")]
    if num:
        handles.insert(2, plt.Line2D([], [], color=AQUA, marker="o", markeredgecolor="white", linestyle="none",
                                     label="numerical method (existence not proved)"))
    a1.legend(handles=handles, loc="upper left", fontsize=9.5, facecolor="white", edgecolor="none", framealpha=1)
    fig.tight_layout()
    OUT.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT, metadata={"Date": None, "Creator": None})
    print("wrote", OUT)
    for name, st in (("before", before), ("now", after)):
        print(name, "minimum known up to order", st.tight, f"| order {PMAX}:", st.lower[PMAX], "to", st.exact[PMAX])


if __name__ == "__main__":
    main()
