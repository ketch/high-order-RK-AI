"""Animation of the bounds on the number of stages of explicit Runge-Kutta methods, 1901 to 2026.

Usage (from any directory):
    python3 figures/history/make_animation.py                 # stills and the MP4 (needs ffmpeg)
    python3 figures/history/make_animation.py --stills-only   # only the PNG stills, for a quick look
    python3 figures/history/make_animation.py --jobs 2        # render with 2 processes

All numbers, dates and captions are read from events.csv, the bounds given by formulas for every
order from formulas.csv, the short author names shown in the plot from labels.csv, and the frame schedule from
schedule.csv, all next to this script. Each frame shows what was known at its date, in the categories of
figures/stage_bounds.svg (lower bound, best numerical methods, exact methods). Bounds given by formulas are
dashed, as in figures/stage_bounds_large.svg, and clipped to the axes. The points and curves that a result
changes are highlighted (a ring and a wide pale line, fading out), with the authors' names next to them
(labels.csv). Before 2026 each change stays on screen for a minimum time (pause in schedule.csv). One caption
line (the newest) is shown. After the last frame the axes zoom out to a larger range of orders (final_zoom in
schedule.csv) and the closing picture, with author and formula next to each dashed curve, is held. At the last frame
the data are compared with the tables in README.md, figures/lower_bounds.txt and the bounds drawn by
figures/stage_bounds_large.py, and the script stops with an error if they differ. A row orders of schedule.csv widens the
range of orders shown from a given time on (to order 100 with the first method of order 50).

Writes figures/history/stage_bounds_history.mp4 and figures/history/stills/*.png.
"""
import argparse
import ast
import csv
import math
import re
import shutil
import subprocess
import tempfile
from dataclasses import dataclass, field, replace
from datetime import datetime, timedelta, timezone
from multiprocessing import Pool
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import patheffects
from matplotlib.ticker import MaxNLocator

HERE = Path(__file__).resolve().parent
TZ = timezone(timedelta(hours=3))  # display time zone (UTC+3), as in schedule.csv
FPS = 30

# Style of figures/stage_bounds.py and figures/stage_differences.py.
INK, MUTED, GRID, AXIS = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11, "axes.edgecolor": AXIS, "text.color": INK,
                     "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED})
LINE = dict(linewidth=2, solid_capstyle="round", solid_joinstyle="round")
DOT = dict(linestyle="none", markersize=6, markeredgewidth=1, markeredgecolor="white")
DASHED = dict(linewidth=1.5, linestyle=(0, (4, 3)))  # as in stage_bounds_large.py
HOLLOW = dict(linestyle="none", markersize=5.5, markerfacecolor="white", markeredgecolor=ORANGE, markeredgewidth=1.6)


# ----------------------------------------------------------------------------------------------- data
@dataclass
class Event:
    time: datetime
    kind: str
    order: int | None
    stages: int | None
    general: bool
    marker: str
    caption: str
    hold: float
    who: str


def parse_time(text, precision):
    if precision == "year":
        return datetime(int(text), 1, 1, tzinfo=TZ)
    t = datetime.fromisoformat(text)
    if t.tzinfo is None:
        raise ValueError(f"time without time zone: {text}")
    return t


def read_events():
    events = []
    with open(HERE / "events.csv", newline="") as f:
        for r in csv.DictReader(f):
            if r["kind"] not in ("lower_bound", "exact_method", "numerical_method", "check", "note"):
                raise ValueError(f"unknown kind {r['kind']!r} in event {r['event']}")
            if len(r["caption"]) > 88:
                raise ValueError(f"caption too long for one line: {r['caption']}")
            events.append(Event(parse_time(r["datetime"], r["precision"]), r["kind"],
                                int(r["order"]) if r["order"] else None, int(r["stages"]) if r["stages"] else None,
                                r["general"] == "yes", r["marker"], r["caption"], float(r["hold_s"] or 0), r["who"]))
    return sorted(events, key=lambda e: e.time)


@dataclass
class Formula:
    id: str
    time: datetime
    kind: str
    p_from: int
    p_to: int
    expression: str  # source text (picklable); compiled once per process
    label: str
    replaces: list

    def __call__(self, p):
        if self.expression not in COMPILED:
            COMPILED[self.expression] = compile_formula(self.expression)
        return eval(COMPILED[self.expression], {"__builtins__": {}}, dict(FUNCS, p=p, q=p // 2))


COMPILED = {}
FUNCS = {"ceil": math.ceil, "floor": math.floor, "sqrt": math.sqrt, "max": max, "min": min}
SAFE = (ast.Expression, ast.BinOp, ast.UnaryOp, ast.BoolOp, ast.Compare, ast.IfExp, ast.Call, ast.Name, ast.Load,
        ast.Constant, ast.operator, ast.unaryop, ast.boolop, ast.cmpop)


def compile_formula(text):
    """An arithmetic expression in p and q = floor(p/2), with the functions of FUNCS only."""
    tree = ast.parse(text, mode="eval")
    for node in ast.walk(tree):
        if not isinstance(node, SAFE) or (isinstance(node, ast.Name) and node.id not in FUNCS | {"p": 0, "q": 0}):
            raise ValueError(f"not allowed in a formula: {ast.dump(node)} in {text!r}")
    return compile(tree, "<formula>", "eval")


def read_formulas():
    out = []
    with open(HERE / "formulas.csv", newline="") as f:
        for r in csv.DictReader(f):
            if r["kind"] not in ("lower", "upper"):
                raise ValueError(f"unknown kind {r['kind']!r} in formula {r['id']}")
            out.append(Formula(r["id"], parse_time(r["datetime"], r["precision"]), r["kind"], int(r["p_from"]),
                               int(r["p_to"]) if r["p_to"] else 10**6, r["expression"], r["label"],
                               r["replaces"].split()))
    ids = {x.id for x in out}
    for x in out:
        if set(x.replaces) - ids:
            raise ValueError(f"formula {x.id} replaces unknown {set(x.replaces) - ids}")
        x(x.p_from)  # fails here if the expression cannot be evaluated
    return sorted(out, key=lambda x: x.time)


def read_labels(events, formulas):
    """Short author names (labels.csv); every who of events.csv and every formula id must have a row."""
    out = {}
    with open(HERE / "labels.csv", newline="") as f:
        for r in csv.DictReader(f):
            if r["type"].startswith("#"):
                continue
            start = datetime.fromisoformat(r["from"]) if r["from"] else datetime.min.replace(tzinfo=TZ)
            if start.tzinfo is None:
                raise ValueError(f"time without time zone in labels.csv: {r}")
            names = out.setdefault((r["type"], r["key"]), [])
            if r["type"] not in ("who", "formula") or start in [a for a, _ in names]:
                raise ValueError(f"bad or repeated row in labels.csv: {r}")
            names.append((start, r["label"]))
            names.sort(key=lambda x: x[0])
            if r["closing"]:
                if r["type"] != "formula":
                    raise ValueError(f"closing text for a non-formula row in labels.csv: {r}")
                out["closing", r["key"]] = r["closing"]
    missing = {("who", e.who) for e in events} | {("formula", x.id) for x in formulas}
    missing -= set(out)
    if missing:
        raise ValueError(f"no row in labels.csv for {sorted(missing)}")
    return out


def name_of(labels, kind, key, time):
    """The label of labels.csv for this author or formula at this time (the row with the latest 'from' <= time)."""
    names = [lab for start, lab in labels[kind, key] if start <= time]
    if not names:
        raise ValueError(f"no label in labels.csv for {kind} {key!r} at {time}")
    return names[-1]


def read_schedule():
    rows = []
    with open(HERE / "schedule.csv", newline="") as f:
        for r in csv.DictReader(f):
            if not r["kind"].startswith("#"):
                rows.append(r)
    return rows


def local(text):
    return datetime.strptime(text, "%Y-%m-%d %H:%M").replace(tzinfo=TZ)


def step_times(start, end, step):
    """Times from start to end (inclusive) in steps like '1 year', '1 month', '1 day', '20 minutes'."""
    n, unit = step.split()
    n = int(n)
    t, out = start, []
    while t <= end:
        out.append(t)
        if unit.startswith("year"):
            t = t.replace(year=t.year + n)
        elif unit.startswith("month"):  # month ends: go to the last day of the month n months later
            first = (t.replace(day=1) + timedelta(days=32 * n)).replace(day=1)
            t = (first + timedelta(days=32)).replace(day=1) - timedelta(days=1)
            t = t.replace(hour=start.hour, minute=start.minute)
        elif unit.startswith("day"):
            t += timedelta(days=n)
        elif unit.startswith("hour"):
            t += timedelta(hours=n)
        elif unit.startswith("minute"):
            t += timedelta(minutes=n)
        else:
            raise ValueError(step)
    return out


# ---------------------------------------------------------------------------------------------- state
@dataclass
class State:
    last: int
    lower: dict
    best: dict
    exact: dict
    numerical: list
    own: list
    hollow: list
    tight: int
    formulas: list = field(default_factory=list)


def known_state(events, formulas, t, extend=()):
    """What was known at time t, in the categories of stage_bounds.py. extend: [(time, order)]: from that time on
    the orders up to that order are shown (rows orders of schedule.csv), even beyond the last order with a method."""
    lower, proved, numer, markers, checked, specific = {}, {}, {}, {}, set(), set()
    seen = [e for e in events if e.time <= t and e.order is not None]
    for e in seen:
        p, s = e.order, e.stages
        if e.kind == "lower_bound":
            lower[p] = max(lower.get(p, 0), s)
        elif e.kind == "exact_method":
            proved[p] = min(proved.get(p, s), s)
        elif e.kind == "numerical_method":
            numer[p] = min(numer.get(p, s), s)
        elif e.kind == "check":
            checked.add((p, s))
        if e.kind in ("exact_method", "numerical_method") and not e.general:
            specific.add(p)
    for e in seen:
        if e.kind == "exact_method" and e.stages == proved[e.order]:
            markers.setdefault(e.order, set()).add(e.marker)
    if not specific:
        return None
    last = max(specific | {o for t0, o in extend if t0 <= t})
    orders = range(1, last + 1)
    low, run = {}, 0
    for p in orders:  # a method of order p also has every lower order
        run = max(run, lower.get(p, 0))
        low[p] = run
    exact = {p: min(s for q, s in proved.items() if q >= p) for p in orders if any(q >= p for q in proved)}
    best = {}
    for p in orders:
        cands = [s for q, s in numer.items() if q >= p] + ([exact[p]] if p in exact else [])
        best[p] = min(cands)
    for p in orders:
        if not low[p] <= best[p] <= exact.get(p, math.inf):
            raise ValueError(f"inconsistent data at {t}, order {p}: {low[p]}, {best[p]}, {exact.get(p)}")
    numerical = [p for p in orders if best[p] < exact.get(p, math.inf)]
    own = [p for p in orders if p in proved and proved[p] == exact[p]]
    hollow = [p for p in own if markers[p] == {"hollow"} and (p, proved[p]) not in checked]
    own = [p for p in own if p not in hollow]
    tight = 0
    for p in orders:
        if low[p] != best[p]:
            break
        tight = p
    seen_f = [x for x in formulas if x.time <= t]
    gone = {i for x in seen_f for i in x.replaces}
    shown = [x for x in seen_f if x.id not in gone]
    for x in shown:  # a formula must not contradict the bounds of events.csv (fail fast on inconsistent data)
        for p in range(x.p_from, min(x.p_to, last) + 1):
            if x.kind == "lower" and x(p) > low[p] + 1e-9:
                raise ValueError(f"{x.id} at order {p}: {x(p)} > lower bound {low[p]} at {t}")
            if x.kind == "upper" and p in exact and x(p) < exact[p] - 1e-9:
                raise ValueError(f"{x.id} at order {p}: {x(p)} < exact methods {exact[p]} at {t}")
    return State(last, low, best, exact, numerical, own, hollow, tight, shown)


def limits(st):
    top = st.exact.get(st.last, st.best[st.last])
    return (st.last + 0.7, 1.1 * top)


# ------------------------------------------------------------------------------------------ highlights
# An item is (curve, order, value) for a point of a curve (curve = "lower", "exact" or "numerical"), or
# ("formula", id, None) for a dashed curve. A highlight shows the items that one author's results changed.
def changes(prev, st):
    """Items of st that differ from prev (None: everything is new)."""
    items = []
    for p in range(1, st.last + 1):  # at the first frame only the methods (the lower bound s >= p is elementary)
        if prev is not None and p <= prev.last and prev.lower[p] != st.lower[p]:
            items.append(("lower", p, st.lower[p]))
    for p, v in st.exact.items():
        if prev is None or prev.exact.get(p) != v or (p in prev.hollow and p in st.own):
            items.append(("exact", p, v))
    for p in st.numerical:
        if prev is None or p not in prev.numerical or prev.best[p] != st.best[p]:
            items.append(("numerical", p, st.best[p]))
    old = set() if prev is None else {x.id for x in prev.formulas}
    items += [("formula", x.id, None) for x in st.formulas if x.id not in old]
    return items


def visible_item(item, st, lims):
    """Whether a changed item is drawn at all (inside the range of orders, or a dashed curve inside the axes)."""
    curve, p, v = item
    if curve == "formula":
        return bool(formula_points({x.id: x for x in st.formulas}[p], *lims))
    return p <= lims[0] and v <= lims[1]


def still_valid(item, st):
    """An item stays highlighted only while the picture still shows it at the same place."""
    curve, p, v = item
    if curve == "formula":
        return p in {x.id for x in st.formulas}
    if curve == "lower":
        return p <= st.last and st.lower[p] == v
    if curve == "exact":
        return st.exact.get(p) == v
    return p in st.numerical and st.best[p] == v


def change_groups(events, formulas, labels, prev_t, new, prev_state, st, t, extend=()):
    """[(label, items)]: the changes of this frame, one group per author name ('' for high-order-RK-AI).
    The new events are applied in time order, one run of events of the same author at a time."""
    groups = {}
    applied = [e for e in events if prev_t is not None and e.time <= prev_t]
    old_f = [x for x in formulas if prev_t is not None and x.time <= prev_t]
    # Start from what was known before, shown in the range of orders of this frame, so that orders that only come
    # into view (rows orders of schedule.csv) are not counted as changes.
    cur = known_state(applied, old_f, t, extend) if prev_state is not None else None
    runs = []
    for e in sorted(new, key=lambda e: e.time):
        lab = name_of(labels, "who", e.who, e.time)
        if runs and runs[-1][0] == lab:
            runs[-1][1].append(e)
        else:
            runs.append((lab, [e]))
    for lab, run in runs:
        applied += run
        nxt = known_state(applied, old_f, t, extend)
        if nxt is None:
            continue
        pts = [i for i in changes(cur, nxt) if i[0] != "formula"]
        if pts:
            groups.setdefault(lab, []).extend(pts)
        cur = nxt
    for i in changes(prev_state, st):
        if i[0] == "formula":
            x = {f.id: f for f in st.formulas}[i[1]]
            groups.setdefault(name_of(labels, "formula", x.id, x.time), []).append(i)
    return list(groups.items())


# --------------------------------------------------------------------------------------------- frames
@dataclass
class Shot:
    time: datetime
    label: str
    state: State
    lims: tuple
    captions: tuple
    frames: int
    still: str = ""
    clock: float = 0.0
    highlights: tuple = ()  # ((label, items, strength from 0 to 1), ...)
    closing: dict = field(default_factory=dict)  # formula id -> text next to the dashed curve (closing picture)


@dataclass
class Highlight:
    start: float  # seconds of video
    label: str
    items: list


def build_shots(events, formulas, labels, schedule):
    seg = [r for r in schedule if r["kind"] == "segment"]
    zoom = [r for r in schedule if r["kind"] == "zoom"][0]
    hl = [r for r in schedule if r["kind"] == "highlight"][0]
    hl_on, hl_fade = float(hl["seconds"]), float(hl["step"])
    hidden = {r["label"] for r in schedule if r["kind"] == "hidden"}  # never drawn
    closing_only = {r["label"] for r in schedule if r["kind"] == "closing_only"} | hidden
    closing_hide = {r["label"] for r in schedule if r["kind"] == "closing_hide"} | hidden
    if (closing_only | closing_hide) - {x.id for x in formulas}:
        raise ValueError(f"unknown formulas in schedule.csv: {(closing_only | closing_hide) - {x.id for x in formulas}}")
    extend = [(local(r["start"]), int(r["step"])) for r in schedule if r["kind"] == "orders"]
    pause = [r for r in schedule if r["kind"] == "pause"][0]
    pause_until, pause_s = local(pause["start"]), float(pause["seconds"])
    keep = float([r for r in schedule if r["kind"] == "caption"][0]["seconds"])
    final = float([r for r in schedule if r["kind"] == "final"][0]["seconds"])
    stills = {local(r["start"]): r["label"] for r in schedule if r["kind"] == "still"}
    frames = []
    for r in seg:
        for t in step_times(local(r["start"]), local(r["end"]), r["step"]):
            frames.append((t, t.strftime(r["label"]), float(r["seconds"])))
    times = [t for t, _, _ in frames]
    assert times == sorted(times) and len(set(times)) == len(times)
    if any(e.time > times[-1] for e in events):
        raise ValueError("events after the last frame of the schedule")
    missing = set(stills) - set(times)
    if missing:
        raise ValueError(f"still times not in the schedule: {missing}")

    shots, active, lights, clock, prev_t, prev_lims, prev_st = [], [], [], 0.0, None, None, None
    last_change = None  # clock at which the last visible change appeared
    pending = []  # [(label, items)]: changes not yet inside the axes
    for t, label, sec in frames:
        new = [e for e in events if (prev_t is None or e.time > prev_t) and e.time <= t]
        st = known_state(events, formulas, t, extend)
        st.formulas = [x for x in st.formulas if x.id not in closing_only]  # those are drawn only at the end
        lims = limits(st)
        if prev_lims is not None:  # the top of the plot never moves down
            lims = (lims[0], max(lims[1], prev_lims[1]))
        groups = change_groups(events, formulas, labels, prev_t, new, prev_st, st, t, extend) if new or prev_st is None else []
        # A highlight starts when its items are first inside the axes (at once, or after a later zoom); items that
        # are never inside the axes get none. A delayed appearance counts as a change for the pause rule.
        start, waiting = [], []
        for lab, items in pending + groups:
            items = [i for i in items if still_valid(i, st)]
            vis = [i for i in items if visible_item(i, st, lims)]
            if vis:
                start.append((lab, vis))
            if len(vis) < len(items):
                waiting.append((lab, [i for i in items if i not in vis]))
        pending = waiting
        visible = bool(start)
        if visible and t < pause_until and last_change is not None and clock - last_change < pause_s:
            pad = round(FPS * (pause_s - (clock - last_change)))  # keep the previous change on screen longer
            shots[-1].frames += pad
            clock += pad / FPS
        if prev_lims is not None and lims != prev_lims:  # zoom with the previous picture, time frozen
            f = max(max(a / b, b / a) for a, b in zip(lims, prev_lims))
            n = round(FPS * float(zoom["seconds"]) * math.log(f) / math.log(float(zoom["step"])))
            n = min(n, round(float(zoom["end"]) * FPS))
            last = shots[-1]
            for k in range(1, n + 1):
                w = 0.5 - 0.5 * math.cos(math.pi * k / (n + 1))
                mid = tuple(a + w * (b - a) for a, b in zip(prev_lims, lims))
                shots.append(Shot(last.time, last.label, last.state, mid, last.captions, 1, clock=clock + (k - 1) / FPS))
            clock += n / FPS
        for lab, items in start:
            lights.append(Highlight(clock, lab, items))
        if visible:
            last_change = clock
        hold = min(sum(e.hold for e in new), 3.0)
        for e in new:
            if e.caption:
                active.append((clock + sec + hold + keep, e.caption))
        active = [(x, c) for x, c in active if x > clock]
        caps = tuple(c for _, c in active[-1:])  # one caption line: the newest
        n = max(1, round(FPS * (sec + hold)))
        shots.append(Shot(t, label, st, lims, caps, n, stills.get(t, ""), clock))
        clock += n / FPS
        prev_t, prev_lims, prev_st = t, lims, st
    shots[-1].frames += round(FPS * final)
    clock += round(FPS * final) / FPS
    fz = [r for r in schedule if r["kind"] == "final_zoom"]
    if fz:  # zoom out to a larger range of orders (same data), then hold the closing picture
        fz = fz[0]
        last, lims = shots[-1], (float(fz["end"]), float(fz["step"]))
        full = known_state(events, formulas, last.time, extend)  # formulas as known at the end, with the closing choices
        end_state = replace(last.state, formulas=[x for x in full.formulas if x.id not in closing_hide])
        n = round(FPS * float(fz["seconds"]))
        for k in range(1, n + 1):
            w = 0.5 - 0.5 * math.cos(math.pi * k / (n + 1))
            mid = tuple(a + w * (b - a) for a, b in zip(last.lims, lims))
            shots.append(Shot(last.time, last.label, end_state, mid, (fz["start"],), 1, clock=clock))
            clock += 1 / FPS
        hold = [r for r in schedule if r["kind"] == "final_hold"][0]
        texts = {}
        for x in end_state.formulas:
            if formula_points(x, *lims):
                if ("closing", x.id) not in labels:
                    raise ValueError(f"no closing text in labels.csv for formula {x.id}")
                texts[x.id] = labels["closing", x.id]
        shots.append(Shot(last.time, last.label, end_state, lims, (fz["start"],), round(FPS * float(hold["seconds"])),
                          fz["label"], clock, closing=texts))
    return add_highlights(shots, lights, hl_on, hl_fade)


def add_highlights(shots, lights, on, fade, piece=3):
    """Split the shots during which a highlight is visible into pieces of a few frames, so that it fades out."""
    def strength(h, c):
        return 1.0 if c - h.start < on else max(0.0, 1 - (c - h.start - on) / fade)

    out = []
    for s in shots:
        end = s.clock + s.frames / FPS
        live = [h for h in lights if h.start < end and h.start + on + fade > s.clock]
        if not live:
            out.append(s)
            continue
        k = 0
        while k < s.frames:
            n = min(piece, s.frames - k)
            c = s.clock + k / FPS
            hs = []
            for h in live:
                w = strength(h, c) if h.start <= c + 1e-9 else 0.0
                items = [i for i in h.items if still_valid(i, s.state)]
                if w > 0 and items:
                    hs.append((h.label, items, w))
            if hs or k == 0 or out[-1].highlights:
                out.append(Shot(s.time, s.label, s.state, s.lims, s.captions, n, s.still if k == 0 else "", c,
                                tuple(hs), s.closing))
            else:
                out[-1].frames += n
            k += n
    return out


# -------------------------------------------------------------------------------------------- drawing
def numerical_segments(num, last):
    """Segments [p-1, p] and [p, p+1] around the orders whose best method is numerical."""
    pts = sorted({q for p in num for q in (p - 1, p, p + 1) if 1 <= q <= last})
    runs, cur = [], []
    for q in pts:
        if cur and q != cur[-1] + 1:
            runs.append(cur)
            cur = []
        cur.append(q)
    return runs + ([cur] if cur else [])


def xticks(xmax):
    top = math.floor(xmax)
    if top <= 12:
        return list(range(1, top + 1))
    step = next(d for d in (5, 10, 20, 25, 50, 100) if top / d <= 10)
    return [1] + list(range(step, top + 1, step))


def runs_of(ps):
    out = []
    for p in sorted(ps):
        if out and p == out[-1][-1] + 1:
            out[-1].append(p)
        else:
            out.append([p])
    return out


COLOR = {"lower": BLUE, "exact": ORANGE, "numerical": AQUA}


def formula_points(x, xmax, ytop):
    """Orders at which a dashed curve is drawn (clipped to the axes; only nonnegative values), or [] if hidden."""
    P = [p for p in range(x.p_from, min(x.p_to, math.floor(xmax)) + 1) if x(p) >= 0]
    if len(P) < 2 or all(x(p) > ytop for p in P):
        return []
    return P


def draw_highlight(ax, st, items, w, xmax, ytop):
    """Ring and wide pale line on the changed points; wide pale line under a new dashed curve. Returns the
    anchor point (x, y, side) for the author's name: side +1 = above the curves, -1 = below."""
    anchors = []
    for curve in ("lower", "exact", "numerical"):
        pts = {p: v for c, p, v in items if c == curve and p <= xmax}
        if not pts:
            continue
        for run in runs_of(pts):
            if len(run) > 1:
                ax.plot(run, [pts[p] for p in run], color=COLOR[curve], alpha=0.35 * w, linewidth=10,
                        solid_capstyle="round", zorder=1.5)
        ax.plot(list(pts), list(pts.values()), "o", markersize=17, markerfacecolor="none",
                markeredgecolor=COLOR[curve], markeredgewidth=2.5, alpha=w, zorder=7)
        vis = [p for p in pts if pts[p] <= ytop]
        if vis:
            p = max(vis) if curve != "lower" else min(vis)
            anchors.append((p, pts[p], -1 if curve == "lower" else 1))
    fs = {x.id: x for x in st.formulas}
    for c, fid, _ in items:
        if c != "formula":
            continue
        x = fs[fid]
        P = formula_points(x, xmax, ytop)
        if not P:
            continue
        ax.plot(P, [x(p) for p in P], color=ORANGE if x.kind == "upper" else BLUE, alpha=0.3 * w, linewidth=9,
                solid_capstyle="round", zorder=1.5)
        inside = [p for p in P if x(p) <= 0.92 * ytop] or P[:1]
        p = inside[len(inside) * 2 // 3]
        anchors.append((p, x(p), 1 if x.kind == "upper" else -1))
    return anchors[0] if anchors else None


def curve_samples(ax, curves):
    """Points along the drawn curves (display coordinates), which the names must not cover."""
    out = []
    for xs, ys in curves:
        for k in range(len(xs) - 1):
            for t in (0, 0.2, 0.4, 0.6, 0.8):
                out.append((xs[k] + t * (xs[k + 1] - xs[k]), ys[k] + t * (ys[k + 1] - ys[k])))
        if xs:
            out.append((xs[-1], ys[-1]))
    return ax.transData.transform(out) if out else []


def place_label(fig, ax, text, anchor, w, taken, renderer, samples=(), style=None, leader=True):
    """The author's name near its anchor: of several offsets, the nearest one that stays inside the axes and does
    not cover the legend, the note, other names or the curves (or, if there is none, the one that covers least)."""
    p, v, side = anchor
    style = style or dict(fontsize=13, fontweight="bold", color=INK)
    arrow = dict(arrowstyle="-", color=MUTED, alpha=w, linewidth=1, shrinkB=9) if leader else None
    near = 12 if leader else 9  # without a leader line, the name starts just outside the ring
    tries = []
    for dy in (near, near + 14, near + 30, near + 50):
        for dx in (near, near + 20, near + 45, near + 75):
            for sx in (-1, 1):
                for sy in (side, -side):
                    cost = math.hypot(dx, dy) + (60 if sy != side else 0)
                    tries.append((cost, sx * dx, sy * dy))
    tries.sort()
    box = ax.get_window_extent(renderer)
    best = None
    for _, dx, dy in tries:
        a = ax.annotate(text, (p, v), xytext=(dx, dy), textcoords="offset points", ha="left" if dx > 0 else "right",
                        va="bottom" if dy > 0 else "top", alpha=w, zorder=8,
                        bbox=dict(facecolor="white", edgecolor="none", alpha=0.85 * w, pad=1.5), arrowprops=arrow,
                        **style)
        bb = a.get_window_extent(renderer).expanded(1.05, 1.15)
        bad = (1000 * (not (box.x0 <= bb.x0 and bb.x1 <= box.x1 and box.y0 <= bb.y0 and bb.y1 <= box.y1))
               + 100 * sum(bb.overlaps(t) for t in taken) + sum(bb.contains(x, y) for x, y in samples))
        if bad == 0:
            taken.append(bb)
            return
        if best is None or bad < best[0]:
            best = (bad, dx, dy)
        a.remove()
    _, dx, dy = best
    a = ax.annotate(text, (p, v), xytext=(dx, dy), textcoords="offset points", ha="left" if dx > 0 else "right",
                    va="bottom" if dy > 0 else "top", alpha=w, zorder=8,
                    bbox=dict(facecolor="white", edgecolor="none", alpha=0.85 * w, pad=1.5), arrowprops=arrow, **style)
    taken.append(a.get_window_extent(renderer))


def two_colors(ax, renderer, text, at, ang, above, style, left=False):
    """'Name: formula' with the name in black and the formula in the curve's color, as two texts side by side.
    at: display point (pixels) at the middle of the edge of the text next to the curve (left: at the middle of its
    left edge); ang: rotation in degrees; above: the text lies above that point (False: below)."""
    name, formula = text.split(": ", 1)
    fig = ax.figure
    size = lambda u: (lambda b: (b.width, b.height))(
        (lambda t: (t.get_window_extent(renderer), t.remove())[0])(fig.text(0, 0, u, fontsize=style["fontsize"])))
    Wn, Hn = size(name + ":")
    gap = 0.3 * style["fontsize"] * fig.dpi / 72
    Wf, H = size(formula)
    W = Wn + gap + Wf
    r = math.radians(ang)
    u, n = (math.cos(r), math.sin(r)), (-math.sin(r), math.cos(r))
    if left:  # horizontal, centered vertically on at
        top = (at[0], at[1] + H / 2)
    else:
        start = (at[0] - u[0] * W / 2, at[1] - u[1] * W / 2)
        top = (start[0] + n[0] * H, start[1] + n[1] * H) if above else start
    fw, fh = fig.bbox.width, fig.bbox.height
    kw = dict(rotation=ang, rotation_mode="anchor", ha="left", va="top", fontsize=style["fontsize"], zorder=8,
              transform=fig.transFigure)
    fig.text(top[0] / fw, top[1] / fh, name + ":", color=INK, **kw)
    fig.text((top[0] + u[0] * (Wn + gap)) / fw, (top[1] + u[1] * (Wn + gap)) / fh, formula, color=style["color"],
             multialignment="left", **kw)


def covers(t, p, r, d, avoid, margin=2.0):
    """Whether the rotated text t (an annotation along a curve at angle r, offset d points across it, as made in
    label_on_curve) covers one of the display points avoid."""
    if len(avoid) == 0:
        return False
    ax = t.axes
    fig = ax.figure
    renderer = fig.canvas.get_renderer()
    rot = t.get_rotation()
    t.set_rotation(0)
    w, h = t.get_window_extent(renderer).width, t.get_window_extent(renderer).height
    t.set_rotation(rot)
    k = fig.dpi / 72
    x0, y0 = ax.transData.transform(t.xy)
    ax0, ay0 = x0 - math.sin(r) * d * k, y0 + math.cos(r) * d * k  # anchor: middle of the edge next to the curve
    u, n = (math.cos(r), math.sin(r)), (-math.sin(r), math.cos(r))
    lo, hi = (0, h) if d > 0 else (-h, 0)
    for sx, sy in avoid:
        a = (sx - ax0) * u[0] + (sy - ay0) * u[1]
        b = (sx - ax0) * n[0] + (sy - ay0) * n[1]
        if -w / 2 - margin <= a <= w / 2 + margin and lo - margin <= b <= hi + margin:
            return True
    return False


def label_on_curve(ax, x, text, above, xmax, ytop, taken, renderer, samples, avoid=()):
    """Text right next to a dashed curve, without a leader line. Where the curve is not steep, the text runs along
    it (rotated to its slope, just above it); where it is steep, the text is horizontal, beside it. The text along the
    curve must not cover the points avoid (display coordinates; the solid curves of the data)."""
    color = ORANGE if x.kind == "upper" else BLUE
    P = [p for p in formula_points(x, xmax, ytop) if x(p) <= ytop]
    box = ax.get_window_extent(renderer)
    fits = lambda bb: (box.x0 <= bb.x0 and bb.x1 <= box.x1 and box.y0 <= bb.y0 and bb.y1 <= box.y1
                       and not any(bb.overlaps(t) for t in taken))
    style = dict(fontsize=12.5, color=color, zorder=8, textcoords="offset points")
    lo, hi = P[0], P[-1]
    tries = [(above, p) for p in sorted(P, key=lambda p: abs(p - (lo + 0.72 * (hi - lo))))]  # about 3/4 of the curve
    if len(avoid):  # if the side asked for is taken by the data, the other side
        tries += [(not side, p) for side, p in tries]
    for above, p in tries:
        a, b = max(lo, p - 6), min(hi, p + 6)
        (x0, y0), (x1, y1) = ax.transData.transform([(a, x(a)), (b, x(b))])
        ang = math.degrees(math.atan2(y1 - y0, x1 - x0))
        if abs(ang) > 60:  # steep here: see below
            continue
        r = math.radians(ang)  # along the curve, 4 points above it (below it if not above)
        d = 4 if above else -4
        t = ax.annotate(text, (p, x(p)), xytext=(-math.sin(r) * d, math.cos(r) * d), ha="center",
                        va="bottom" if above else "top",
                        rotation=ang, rotation_mode="anchor", **style)
        bb = t.get_window_extent(renderer)
        if fits(bb) and not covers(t, p, r, d, avoid):  # the box of a rotated text is much larger than the text: not added to taken
            t.remove()
            ax0, ay0 = ax.transData.transform((p, x(p)))
            k = d * ax.figure.dpi / 72
            two_colors(ax, renderer, text, (ax0 - math.sin(r) * k, ay0 + math.cos(r) * k), ang, above, style)
            return
        t.remove()
    Q = formula_points(x, xmax, ytop)  # steep curve: horizontal text to its right, where the drawn line has height y
    for f in (0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.2):
        y = f * ytop
        for a, b in zip(Q, Q[1:]):
            if x(a) <= y <= x(b):
                xc = a + (y - x(a)) / (x(b) - x(a))
                t = ax.annotate(text, (xc, y), xytext=(8, 0), ha="left", va="center", **style)
                bb = t.get_window_extent(renderer)
                if fits(bb) and not any(bb.contains(u, v) for u, v in samples):
                    taken.append(bb)
                    t.remove()
                    (u0, v0) = ax.transData.transform((xc, y))
                    two_colors(ax, renderer, text, (u0 + 8 * ax.figure.dpi / 72, v0), 0, None, style, left=True)
                    return
                t.remove()
    raise ValueError(f"no free place next to the dashed curve {x.id} for {text!r}")


def draw(shot, path):
    st, (xmax, ytop) = shot.state, shot.lims
    orders = list(range(1, st.last + 1))
    fig = plt.figure(figsize=(1280 / 120, 720 / 120), facecolor="white")
    fig.text(0.035, 0.955, "Stages needed by explicit Runge–Kutta methods", fontsize=15, ha="left", va="center",
             color=MUTED)
    fig.text(0.035, 0.895, shot.label, fontsize=22, ha="left", va="center", fontweight="bold", color=INK)
    for c in shot.captions:
        fig.text(0.035, 0.835, c, fontsize=14.5, ha="left", va="center", color=INK)

    ax = fig.add_axes([0.075, 0.095, 0.905, 0.70])
    lo = [st.lower[p] for p in orders]
    up = [st.best[p] for p in orders]
    ex = [p for p in orders if p in st.exact]
    ax.fill_between(orders, lo, up, color=BLUE, alpha=0.14, linewidth=0)
    ax.fill_between(ex, [st.best[p] for p in ex], [st.exact[p] for p in ex], color=ORANGE, alpha=0.14, linewidth=0)
    dashed = set()
    for x in st.formulas:  # clipped to the axes; only the part with nonnegative values
        P = formula_points(x, xmax, ytop)
        if P:
            ax.plot(P, [x(p) for p in P], color=ORANGE if x.kind == "upper" else BLUE, zorder=2, **DASHED)
            dashed.add(x.kind)
    ax.plot(ex, [st.exact[p] for p in ex], color=ORANGE, zorder=3, **LINE)
    for run in numerical_segments(st.numerical, st.last):
        ax.plot(run, [st.best[p] for p in run], color=AQUA, zorder=3, **LINE)
    ax.plot(orders, lo, color=BLUE, zorder=4, **LINE)
    small = {"markersize": 3.5, "markeredgewidth": 0.5} if xmax > 2 * st.last else {}  # closing zoom
    ax.plot(st.own, [st.exact[p] for p in st.own], "s", color=ORANGE, zorder=5, **(DOT | small))
    ax.plot(st.hollow, [st.exact[p] for p in st.hollow], "s", zorder=5, **HOLLOW)
    ax.plot(st.numerical, [st.best[p] for p in st.numerical], "o", color=AQUA, zorder=5, **(DOT | small))
    renderer = fig.canvas.get_renderer()
    taken = []
    tight = st.tight if xmax <= st.last + 1 else 0  # no note during the closing zoom
    if tight:  # as in stage_bounds.py, but below the curves when the point is high in the plot
        if st.best[st.tight] <= 0.4 * ytop and st.tight < 0.2 * xmax:  # near the y-axis: to the right of the point
            where = dict(xytext=(14, 34), ha="left", va="bottom")
        elif st.best[st.tight] <= 0.4 * ytop:
            where = dict(xytext=(-14, 34), ha="right", va="bottom")
        elif st.tight < st.last - 1:
            where = dict(xytext=(16, -40), ha="left", va="top")
        else:
            where = dict(xytext=(10, -70), ha="right", va="top")
        a = ax.annotate(f"minimum known\nup to order {st.tight}", (st.tight, st.best[st.tight]),
                        textcoords="offset points", fontsize=12, color=MUTED, zorder=6,
                        arrowprops=dict(arrowstyle="-", color=MUTED, linewidth=1, shrinkB=5),
                        bbox=dict(facecolor="white", edgecolor="none", pad=1), **where)
    handles = [plt.Line2D([], [], color=ORANGE, marker="s", markeredgecolor="white", linewidth=2, label="upper bound, exact methods"),
               plt.Line2D([], [], color=AQUA, marker="o", markeredgecolor="white", linewidth=2, label="best numerical methods (existence not proved)"),
               plt.Line2D([], [], color=BLUE, linewidth=2, label="lower bound")]
    if st.hollow:
        handles.insert(1, plt.Line2D([], [], marker="s", label="exact methods stated by D. K. Zhang, not checked in high-order-RK-AI", **HOLLOW))
    if "upper" in dashed:
        handles.insert(0, plt.Line2D([], [], color=ORANGE, label="global upper bound (construction)", **DASHED))
    if "lower" in dashed:
        handles.append(plt.Line2D([], [], color=BLUE, label="global lower bound", **DASHED))
    leg = ax.legend(handles=handles, loc="upper left", fontsize=11.5, frameon=False, labelspacing=0.35)
    for txt in leg.get_texts():  # transparent legend: a thin white outline keeps the text readable over curves
        txt.set_path_effects([patheffects.withStroke(linewidth=3, foreground="white")])
    leg.set_zorder(9)
    ax.set_xlabel("order p", fontsize=13)
    ax.set_ylabel("number of stages", fontsize=13)
    ax.set_xlim(0.5, xmax)
    ax.set_ylim(0, ytop)
    ax.set_xticks(xticks(xmax))
    ax.yaxis.set_major_locator(MaxNLocator(nbins=7, integer=True))
    ax.tick_params(labelsize=12)
    style(ax)
    taken.append(leg.get_window_extent(renderer))
    curves = [(orders, lo), (ex, [st.exact[p] for p in ex])]
    curves += [(run, [st.best[p] for p in run]) for run in numerical_segments(st.numerical, st.last)]
    for x in st.formulas:
        P = formula_points(x, xmax, ytop)
        curves.append((P, [min(x(p), 2 * ytop) for p in P]))
    data_samples = curve_samples(ax, curves[:2 + len(numerical_segments(st.numerical, st.last))])  # solid curves only
    samples = curve_samples(ax, curves)
    if tight:
        taken.append(a.get_window_extent(renderer))
    names = {}
    for lab, items, w in shot.highlights:  # older highlights first, so that the newest is drawn on top
        anchor = draw_highlight(ax, st, items, w, xmax, ytop)
        if lab and anchor:
            names[lab] = (anchor, w)  # one name per author: the newest place
    for lab, (anchor, w) in names.items():
        place_label(fig, ax, lab, anchor, w, taken, renderer, samples, leader=False)
    fs = {x.id: x for x in st.formulas}
    top = {k: max((fs[f] for f in shot.closing if fs[f].kind == k), key=lambda x: x(math.floor(xmax)), default=None)
           for k in ("lower", "upper")}
    for fid, text in shot.closing.items():  # closing picture: author and formula next to each dashed curve
        x = fs[fid]
        above = x is top[x.kind]  # the highest curve of each kind: text above it; the others: below
        label_on_curve(ax, x, text, above, xmax, ytop, taken, renderer, samples, data_samples)
    fig.savefig(path, dpi=120, facecolor="white")
    plt.close(fig)


def style(ax):
    ax.grid(color=GRID, linewidth=1)
    ax.set_axisbelow(True)
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(length=0)


def draw_job(args):
    draw(*args)


# ------------------------------------------------------------------------------------- final check
def figure_values(path, names):
    """The top-level functions and constants with these names in a figure script, read without running the script
    (running stage_bounds.py would rewrite its SVG)."""
    tree = ast.parse(path.read_text())
    keep = [n for n in tree.body if (isinstance(n, ast.FunctionDef) and n.name in names)
            or (isinstance(n, ast.Assign) and any(getattr(x, "id", None) in names for x in n.targets))]
    ns = {}
    exec(compile(ast.Module(body=keep, type_ignores=[]), str(path), "exec"), ns)
    missing = set(names) - set(ns)
    if missing:
        raise ValueError(f"not found in {path}: {missing}")
    return [ns[n] for n in names]


def check_final(st):
    """The last frame must agree with README.md (tables of stage_bounds.py), figures/lower_bounds.txt and, at every
    order up to its PMAX, with the bounds drawn by figures/stage_bounds_large.py."""
    lines = (HERE.parents[1] / "README.md").read_text().splitlines()

    def rows(head, ks, optional=False):
        i = [k for k, s in enumerate(lines) if s.startswith(head)]
        if optional and not i:
            return None
        assert len(i) == 1, head
        return [[c.strip() for c in lines[i[0] + k].strip().strip("|").split("|")[1:]] for k in ks]

    o, lo, me = rows("| explicit, order |", (0, 2, 3))
    orders = [int(c) for c in o]
    best = {p: int(re.match(r"\d+", c).group()) for p, c in zip(orders, me)}
    lower = {p: int(re.match(r"\d+", c).group()) for p, c in zip(orders, lo)}  # cells may carry a footnote mark
    numerical = {p for p, c in zip(orders, me) if c.endswith("*")}
    ex = rows("| exact, order |", (0, 2), optional=True)  # absent when no best method is numerical only
    exact_num = {int(p): int(s) for p, s in zip(*ex)} if ex else {}
    txt = (HERE.parent / "lower_bounds.txt").read_text().split("\n")
    lb = {int(a): int(b) for a, b in (l.split() for l in txt if l and not l.startswith("#"))}
    errors = []
    for p in orders:
        if st.best[p] != best[p]:
            errors.append(f"best at order {p}: {st.best[p]} != README {best[p]}")
        if st.lower[p] != lower[p]:
            errors.append(f"lower at order {p}: {st.lower[p]} != README {lower[p]}")
        if p in lb and st.lower[p] != lb[p]:
            errors.append(f"lower at order {p}: {st.lower[p]} != lower_bounds.txt {lb[p]}")
    if set(st.numerical) & set(orders) != numerical:
        errors.append(f"numerical orders {st.numerical} != README {sorted(numerical)}")
    for p, s in exact_num.items():
        if st.exact[p] != min(v for q, v in exact_num.items() if q >= p):
            errors.append(f"exact at order {p}: {st.exact[p]} != README {s}")
    for p in orders:
        if p not in numerical and st.exact[p] != best[p]:
            errors.append(f"exact at order {p}: {st.exact[p]} != best {best[p]}")
    if st.hollow:
        errors.append(f"hollow markers left at orders {st.hollow}")
    # figures/stage_bounds_large.py: lower bounds from lower_bounds.txt (README below order 12), upper bound from the
    # methods of README, its BEYOND methods and the general construction, with monotonicity in the order.
    construction, classical = figure_values(HERE.parent / "stage_bounds.py", ["construction", "CLASSICAL"])
    beyond, pmax = figure_values(HERE.parent / "stage_bounds_large.py", ["BEYOND", "PMAX"])
    proved = {p: s for p, s in (best | classical).items() if p not in numerical} | exact_num
    for p in range(max(proved) + 1, max(orders) + 1):
        proved[p] = construction(p)
    count = {p: beyond.get(p, proved.get(p, construction(p) if p >= 3 else p)) for p in range(1, pmax + 1)}
    up = {p: min(s for q, s in count.items() if q >= p) for p in count}
    low = {p: s for p, s in (lower | classical).items() if p < 12} | lb
    if st.last != pmax:
        errors.append(f"last order {st.last} != PMAX {pmax} of stage_bounds_large.py")
    for p in range(1, min(pmax, st.last) + 1):
        if st.lower[p] != low.get(p):
            errors.append(f"lower at order {p}: {st.lower[p]} != stage_bounds_large {low.get(p)}")
        if st.exact.get(p) != up[p] or (p > max(orders) and st.best[p] != up[p]):
            errors.append(f"upper at order {p}: {st.exact.get(p)}, best {st.best[p]} != stage_bounds_large {up[p]}")
    if errors:
        raise SystemExit("final frame differs from README.md / lower_bounds.txt / stage_bounds_large.py:\n" + "\n".join(errors))


# ---------------------------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--jobs", type=int, default=1)
    ap.add_argument("--stills-only", action="store_true")
    ap.add_argument("--no-check", action="store_true", help="skip the comparison with README.md")
    ap.add_argument("--out", default=str(HERE / "stage_bounds_history.mp4"))
    a = ap.parse_args()

    events, formulas, schedule = read_events(), read_formulas(), read_schedule()
    labels = read_labels(events, formulas)
    shots = build_shots(events, formulas, labels, schedule)
    if not a.no_check:
        check_final(shots[-1].state)
    total = sum(s.frames for s in shots) / FPS
    print(f"{len(shots)} distinct pictures, {sum(s.frames for s in shots)} frames at {FPS} fps, {total:.1f} s")

    stills = HERE / "stills"
    stills.mkdir(exist_ok=True)
    jobs = [(s, stills / f"{s.still}.png") for s in shots if s.still]
    if a.stills_only:
        for j in jobs:
            draw(*j)
        return
    if shutil.which("ffmpeg") is None:
        raise SystemExit("ffmpeg not found")
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        jobs += [(s, tmp / f"{k:05d}.png") for k, s in enumerate(shots)]
        with Pool(a.jobs) as pool:
            pool.map(draw_job, jobs, chunksize=4)
        with open(tmp / "list.txt", "w") as f:
            for k, s in enumerate(shots):
                f.write(f"file '{tmp / f'{k:05d}.png'}'\nduration {s.frames / FPS:.6f}\n")
            f.write(f"file '{tmp / f'{len(shots) - 1:05d}.png'}'\n")
        subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-f", "concat", "-safe", "0", "-i", str(tmp / "list.txt"),
                        "-vf", f"fps={FPS},format=yuv420p", "-c:v", "libx264", "-crf", "23", "-preset", "slow",
                        "-movflags", "+faststart", a.out], check=True)
    print("wrote", a.out)


if __name__ == "__main__":
    main()
