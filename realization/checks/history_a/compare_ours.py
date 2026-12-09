"""Compare high-order-RK-AI rows of events.csv and formulas.csv with the first commit of each FINDINGS item."""
import csv, json, re
from datetime import datetime
from pathlib import Path
R = Path(__file__).resolve().parents[3]
F = json.load(open(Path(__file__).parent / "findings_first.json"))
first, heads = F["first"], F["heads"]
def rows():
    for fn in ("events.csv", "formulas.csv"):
        for i, r in enumerate(csv.DictReader(open(R / "figures/history" / fn))):
            yield fn, i + 2, r
seen = set()
for fn, ln, r in rows():
    m = re.search(r"FINDINGS item (\d+) \(first in commit (\w+)\)", r["source"])
    if not m:
        continue
    n, h = m.group(1), m.group(2)
    key = (fn, r.get("event") or r.get("id"), r["datetime"], h)
    if key in seen:
        continue
    seen.add(key)
    f = first.get(n)
    hs = {x[0]: x[1] for x in heads[n]}
    t = datetime.fromisoformat(r["datetime"])
    status = []
    if f[0] == h:
        status.append("first-commit OK")
    elif h in hs:
        status.append("heading-change commit")
    else:
        status.append(f"MISMATCH first={f[0]} {f[1]}")
    cd = hs.get(h, f[1] if f[0] == h else None)
    if cd and datetime.fromisoformat(cd) != t:
        status.append(f"DATE MISMATCH commit {cd}")
    print(fn, ln, key[1], n, h, r["datetime"], "|", "; ".join(status))
