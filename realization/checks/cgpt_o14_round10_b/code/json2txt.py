"""Convert ChatGPT's centres.json / main.json (data: residues mod 1000003) to plain text lines
'key index c0 c1 ...' (ascending coefficients) for our Julia scripts. Reads data only."""
import json, sys
out = open(sys.argv[3], 'w')
d = json.load(open(sys.argv[1]))
for key, v in d.items():
    for i, a in enumerate(v):
        out.write(f"{key} {i} " + " ".join(str(int(x)) for x in (a or [])) + "\n")
m = json.load(open(sys.argv[2]))
for i, a in enumerate(m):
    out.write(f"main {i} " + " ".join(str(int(x)) for x in a) + "\n")
