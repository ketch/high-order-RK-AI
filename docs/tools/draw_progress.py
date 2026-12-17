"""Draw the two 72-hour windows on the AI page with the Python standard library.

Run python3 docs/tools/draw_progress.py from the project root.
"""
import csv
from datetime import datetime, timedelta
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "docs/assets/figures/progress.svg"
NOTES = datetime.fromisoformat("2026-12-07T06:48:00+03:00")
START, END = NOTES - timedelta(days=3), NOTES + timedelta(days=3)

# Two proofs were committed before the joint update to FINDINGS.md at 10:51.
PROOFS = {
    "findings_41": NOTES.replace(hour=8, minute=39, second=10),  # e1bb6b9d
    "findings_42": NOTES.replace(hour=9, minute=56, second=40),  # 5b7a9830
}


def first_results():
    bounds = json.loads((ROOT / "docs/_data/bounds.json").read_text())["explicit"]
    minima = {b["p"]: b["lower"] for b in bounds if b["lower"] == b["upper"]}
    methods, proofs = {}, {}
    with (ROOT / "figures/history/events.csv").open(newline="") as f:
        for row in csv.DictReader(f):
            event = row["event"]
            if not event.startswith("findings_") or row["general"] != "no":
                continue
            when = datetime.fromisoformat(row["datetime"])
            if when > END:
                continue
            p = int(row["order"])
            if row["kind"] == "exact_method" and p > 10:
                methods[p] = min(when, methods.get(p, when))
            elif (row["kind"] == "lower_bound" and p > 8
                  and minima.get(p) == int(row["stages"])):
                when = PROOFS.get(event, when)
                proofs[p] = min(when, proofs.get(p, when))

    # Check the counts in the caption, including orders filled in after order 31.
    assert set(methods) == set(range(11, 32)) and START <= methods[11] < NOTES
    assert all(methods[p].date() == (NOTES + timedelta(days=1)).date() for p in range(12, 32))
    assert set(proofs) == set(range(9, 14)) and START <= proofs[9] < NOTES
    assert all(NOTES < proofs[p] and proofs[p].date() == NOTES.date() for p in range(10, 14))
    return methods, proofs


def records(results):
    """Highest order so far. Collapse results logged in the same commit."""
    orders = {}
    for p, when in results.items():
        orders[when] = max(p, orders.get(when, 0))
    best = 0
    for when, p in sorted(orders.items()):
        if p > best:
            best = p
            yield when, p


def panel(results, heading, color, top, bottom, ticks):
    def y(p):
        return bottom - (p - ticks[0]) * (bottom - top) / (ticks[-1] - ticks[0])

    parts = [
        f'<text x="50" y="{top-53}" fill="{color}" font-size="26" font-weight="bold">{heading}</text>',
        f'<rect x="440" y="{top-40}" width="390" height="{bottom-top+60}" fill="#f1f6fa"/>',
    ]
    for p in ticks:
        parts.append(f'<path d="M50 {y(p):g}H830" stroke="#cedae4"/>')
        parts.append(f'<text x="37" y="{y(p)+7:g}" text-anchor="end">{p}</text>')
    for x in range(50, 831, 130):
        style = ('stroke="#385673" stroke-width="2.5" stroke-dasharray="6 5"'
                 if x == 440 else 'stroke="#dfe7ee"')
        parts.append(f'<path d="M{x} {top-40}V{bottom+20}" {style}/>')

    points = [(50 + 780 * (t - START) / (END - START), p) for t, p in records(results)]
    x0, p0 = points[0]
    line = f'M{x0:.1f} {y(p0):g}' + ''.join(f'H{x:.1f}V{y(p):g}' for x, p in points[1:])
    parts.append(f'<path d="{line}H830" stroke="{color}" fill="none" stroke-width="5" stroke-linejoin="round"/>')
    for x, p in points:
        parts.append(f'<circle cx="{x:.1f}" cy="{y(p):g}" r="5.5" fill="{color}" stroke="white" stroke-width="1.5"/>')
    for x, p in (points[0], points[-1]):
        bg = '#f1f6fa' if x > 440 else 'white'
        label = f'Order {p}'
        start = max(top-40, y(p)-36)
        parts.append(f'<rect x="{x+8:.1f}" y="{start:g}" width="112" height="{y(p)-7-start:g}" fill="{bg}"/>')
        parts.append(f'<text x="{x+12:.1f}" y="{y(p)-13:g}" font-size="25" font-weight="bold" fill="{color}">{label}</text>')
    return '\n'.join(parts)


def draw(methods, proofs):
    days = []
    for i in range(7):
        style = ' fill="#122f50" font-weight="bold"' if i == 3 else ''
        days.append(f'<text x="{50+130*i}" y="601"{style}>Dec {4+i}</text>')
    return f"""<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 880 616" role="img" aria-labelledby="title desc">
<title id="title">Ketcheson’s team, December 4–10, 2026</title>
<desc id="desc">The dashed line marks the sharing of Verner’s notes with Claude on December 7 at 06:48, KAUST time. The highest order of a certified method rose from 11 to 31 on December 8. The highest order with a sharp lower bound rose from 9 to 13 on December 7.</desc>
<rect width="880" height="616" fill="white"/>
<g fill="#465f77" font-family="Helvetica, Arial, sans-serif" font-size="21">
  <g text-anchor="middle" font-size="22">
    <text x="154" y="35">72 hours before</text>
    <text x="726" y="35">72 hours after</text>
    <g fill="#122f50" font-weight="bold">
      <text x="440" y="26">Verner’s notes sent to Claude</text>
      <text x="440" y="53">Dec 7, 2026 · 06:48</text>
    </g>
  </g>
  {panel(methods, "Highest order of a certified method", "#af4c0a", 154, 314, [10, 15, 20, 25, 30])}
  {panel(proofs, "Highest order with a sharp lower bound", "#155ea4", 433, 549, [9, 10, 11, 12, 13])}
  <g text-anchor="middle">{''.join(days)}</g>
</g>
</svg>
"""


if __name__ == "__main__":
    OUT.write_text(draw(*first_results()), encoding="utf-8")
