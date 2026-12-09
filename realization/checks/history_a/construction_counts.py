"""Compare the stage counts of event findings_55_2efbafe with figures/stage_bounds.construction(p)."""
import csv, sys
from pathlib import Path
R = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(R / "figures"))
import importlib.util
src = (R / "figures/stage_bounds.py").read_text()
ns = {}
exec(src[src.index("def construction"):src.index("def read_rows")], ns)
c = ns["construction"]
rows = {int(r["order"]): int(r["stages"]) for r in csv.DictReader(open(R / "figures/history/events.csv")) if r["event"] == "findings_55_2efbafe"}
for p in sorted(rows):
    print(p, rows[p], c(p), "" if rows[p] == c(p) else "DIFF", round(2/3*p**1.5 + 4*p, 1))
