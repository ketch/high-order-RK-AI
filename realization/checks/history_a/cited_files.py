"""For each high-order-RK-AI row: do the files cited after the FINDINGS reference exist at the cited commit (and at HEAD)?"""
import csv, re, subprocess
from pathlib import Path
R = Path(__file__).resolve().parents[3]
def exists(rev, path):
    path = path.rstrip("/")
    r = subprocess.run(["git", "-C", str(R), "ls-tree", "-d" if False else "", rev, "--", path], capture_output=True, text=True)
    out = subprocess.run(["git", "-C", str(R), "ls-tree", "--name-only", rev, path], capture_output=True, text=True).stdout.strip()
    if out:
        return True
    # glob-like patterns (s2[01]_..., *): list the parent directory
    parent = path.rsplit("/", 1)[0]
    names = subprocess.run(["git", "-C", str(R), "ls-tree", "--name-only", rev, parent + "/"], capture_output=True, text=True).stdout.split()
    pat = re.compile("^" + re.escape(path).replace(r"\*", ".*").replace(r"\[01\]", "[01]") + ".*$")
    return any(pat.match(n) for n in names)
seen = set()
for fn in ("events.csv", "formulas.csv"):
    for r in csv.DictReader(open(R / "figures/history" / fn)):
        m = re.search(r"FINDINGS item (\d+) \(first in commit (\w+)\);\s*(.*)$", r["source"])
        if not m:
            continue
        h = m.group(2)
        for p in re.split(r",\s*|;\s*", m.group(3)):
            p = p.strip()
            if not p or "/" not in p or (h, p) in seen:
                continue
            seen.add((h, p))
            a, b = exists(h, p), exists("HEAD", p)
            if not a:
                print(f"{r.get('event') or r.get('id')}: {p} at {h}: {a}, at HEAD: {b}")
print(len(seen), "file citations checked")
