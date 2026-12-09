"""Print, for each high-order-RK-AI event group, the row data and the item text at the cited commit."""
import csv, re, subprocess, sys
from collections import OrderedDict
from pathlib import Path
R = Path(__file__).resolve().parents[3]
def git(*a):
    return subprocess.run(["git", "-C", str(R), *a], capture_output=True, text=True, check=True).stdout
def item(h, n):
    txt = git("show", f"{h}:FINDINGS.md").split("\n")
    out, on = [], False
    for l in txt:
        m = re.match(r"^(\d+)\. ", l)
        if m:
            on = int(m.group(1)) == n
        if on:
            out.append(l)
    return " ".join(out)
g = OrderedDict()
for r in csv.DictReader(open(R / "figures/history/events.csv")):
    m = re.search(r"FINDINGS item (\d+) \(first in commit (\w+)\)", r["source"])
    if m:
        g.setdefault((r["event"], r["kind"], int(m.group(1)), m.group(2)), []).append(r)
N = int(sys.argv[1]) if len(sys.argv) > 1 else 600
for (e, k, n, h), rs in g.items():
    print(f"== {e} {k} item {n} @{h}: " + ",".join(f"{r['order']}:{r['stages']}" for r in rs) + f" | cap: {rs[0]['caption']}")
    print("   ", item(h, n)[:N])
