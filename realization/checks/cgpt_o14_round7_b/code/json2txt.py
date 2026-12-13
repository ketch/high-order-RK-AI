# Convert a round-6 points-P.json (keys p, modulus, base=[X, D, c] in ascending powers) to plain text:
# line 1: p; line 2: modulus coefficients; lines 3-5: X, D, c coefficients. Also boundary.json groups.
import json, sys

src, dst = sys.argv[1], sys.argv[2]
d = json.load(open(src))
with open(dst, "x") as out:
    if "modulus" in d:
        out.write(str(d["p"]) + "\n")
        for v in [d["modulus"]] + d["base"]:
            out.write(" ".join(str(int(x)) for x in v) + "\n")
    else:
        # boundary.json: zero = list of 3 groups (h, x, D, T, s, beta); third = (h, k, x, D, T, s, beta)
        for gi, g in enumerate(d["zero"]):
            out.write("group zero%d\n" % gi)
            for key in ["h", "x", "D", "T", "s", "beta"]:
                out.write(key + " " + " ".join(str(int(x)) for x in g[key]) + "\n")
        g = d["third"]
        out.write("group third\n")
        for key in ["h", "k", "x", "D", "T", "s", "beta"]:
            out.write(key + " " + " ".join(str(int(x)) for x in g[key]) + "\n")
