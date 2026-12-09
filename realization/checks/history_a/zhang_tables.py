import re, sys
from datetime import datetime, timedelta, timezone
def table(path, lower):
    rows = [l for l in open(path) if l.startswith("|")]
    head = [c.strip() for c in rows[0].strip().strip("|").split("|")]
    out = {}
    for l in rows[2:]:
        c = [x.strip() for x in l.strip().strip("|").split("|")]
        if not c[0].isdigit():
            continue
        if "ERK" in head:
            v = c[head.index("ERK")]
        else:
            v = c[-1].split("/")[0]
        m = re.search(r"\d+", v)
        out[int(c[0])] = int(m.group()) if m else v
    return head, out
for kind, lower in (("upper-bounds", False), ("lower-bounds", True)):
    print("##", kind)
    prev = None
    for line in reversed(open(f"commits_{kind}.txt").read().split("\n")):
        if not line.strip(): continue
        sha, d = line.split()[:2]
        t = datetime.fromisoformat(d.replace("Z", "+00:00")).astimezone(timezone(timedelta(hours=-8)))
        head, tab = table(f"{'ub' if not lower else 'lb'}/{sha}.md", lower)
        if prev is None:
            print(sha, t.isoformat(), head, tab)
        else:
            ch = {p: (prev.get(p), v) for p, v in tab.items() if prev.get(p) != v}
            if ch: print(sha, t.isoformat(), ch, "" if head == ph else head)
        prev, ph = tab, head
