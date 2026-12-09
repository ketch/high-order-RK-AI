"""Independent computation of the final state from events.csv (checker a)."""
import csv, sys
from pathlib import Path
R = Path(__file__).resolve().parents[3]
rows = list(csv.DictReader(open(R / "figures/history/events.csv")))
low, ex, num = {}, {}, {}
for r in rows:
    if not r["order"]:
        continue
    p, s = int(r["order"]), int(r["stages"])
    d = {"lower_bound": low, "exact_method": ex, "numerical_method": num}.get(r["kind"])
    if d is None:
        continue
    if r["kind"] == "lower_bound":
        d[p] = max(d.get(p, 0), s)
    else:
        d[p] = min(d.get(p, 10**9), s)
P = range(1, 32)
L = {p: max(v for q, v in low.items() if q <= p) for p in P}
E = {p: min(v for q, v in ex.items() if q >= p) for p in P}
B = {p: min([E[p]] + [v for q, v in num.items() if q >= p]) for p in P}
for p in P:
    print(p, L[p], B[p], E[p], "*" if B[p] < E[p] else "")
