"""Convert round 7's boundary.json (data) to text: 'group NAME' then 'key n a0 a1 ...' lines (ascending, mod p)."""
import json, sys
d = json.load(open(sys.argv[1]))
with open(sys.argv[2], 'w') as f:
    groups = [(f"zero{i}", g) for i, g in enumerate(d['zero'])] + [("third", d['third'])]
    for name, g in groups:
        f.write(f"group {name} {len(g)}\n")
        for key, arr in g.items():
            f.write(key + " " + " ".join(str(int(x)) for x in arr) + "\n")
