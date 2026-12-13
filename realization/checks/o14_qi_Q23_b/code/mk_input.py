"""Write the integer polynomials W, D, R1, E (own parser, polys.py) in a plain format for resmod.c:
a line "NAME nterms" (order W, D, R1, E; resmod.c reads the first three), then nterms lines "eY ec eb coefficient" (decimal, signed).
Usage: python3 mk_input.py INPUT_FOLDER OUTFILE"""
import sys
from polys import load

W, D, E, R1, lcD = load(sys.argv[1])
with open(sys.argv[2], "w") as f:
    for name, P in [("W", W), ("D", D), ("R1", R1), ("E", E)]:
        f.write("%s %d\n" % (name, len(P)))
        for e, c in sorted(P.items()):
            f.write("%d %d %d %d\n" % (e[0], e[1], e[2], c))
print("written", sys.argv[2], "terms", len(W), len(D), len(R1), len(E))
