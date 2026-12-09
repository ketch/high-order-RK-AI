"""For every FINDINGS.md item: first commit containing it, author date, and every commit that changed its heading line.
Writes findings_first.json. Checker a, read-only git use."""
import json, re, subprocess
from pathlib import Path
R = Path(__file__).resolve().parents[3]
def git(*a):
    return subprocess.run(["git", "-C", str(R), *a], capture_output=True, text=True, check=True).stdout
log = git("log", "--reverse", "--format=%H %h %aI", "--", "FINDINGS.md").split("\n")
first, heads = {}, {}
for line in log:
    if not line.strip():
        continue
    H, h, d = line.split()
    txt = git("show", f"{H}:FINDINGS.md")
    items = {}
    cur = None
    for l in txt.split("\n"):
        m = re.match(r"^(\d+)\. (.*)", l)
        if m:
            cur = int(m.group(1)); items[cur] = m.group(2)
    for n, head in items.items():
        if n not in first:
            first[n] = (h, d, head[:300])
            heads[n] = [(h, d, head[:300])]
        elif heads[n][-1][2] != head[:300]:
            heads[n].append((h, d, head[:300]))
json.dump({"first": first, "heads": heads}, open(Path(__file__).parent / "findings_first.json", "w"), indent=1)
print(len(first), "items")
