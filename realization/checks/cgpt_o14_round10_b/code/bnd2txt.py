"""Convert ChatGPT's round-7 boundary.json (scale-zero supports, residues mod 1000003; data only) to text lines
'group field c0 c1 ...'."""
import json, sys
B = json.load(open(sys.argv[1]))
out = open(sys.argv[2], 'w')
for i, e in enumerate(B['zero']):
    for f, v in e.items():
        out.write(f"zero{i} {f} " + " ".join(str(int(x)) for x in v) + "\n")
for f, v in B['third'].items():
    out.write(f"third {f} " + " ".join(str(int(x)) for x in v) + "\n")
