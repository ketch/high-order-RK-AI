"""Convert ChatGPT's centres.json (data) to plain text: one block per group:
   'group NAME NARRAYS' then one line per array (ascending coefficients modulo p)."""
import json, sys
d = json.load(open(sys.argv[1]))
with open(sys.argv[2], 'w') as f:
    for g, arrs in d.items():
        f.write(f"group {g} {len(arrs)}\n")
        for a in arrs:
            f.write(" ".join(str(int(x)) for x in a) + "\n")
