import sys
sys.path.insert(0, ".")
from polyparse import parse, read_named
P = read_named(sys.argv[1])
R1 = parse(open(sys.argv[2]).read())
F = {"W": P["W"], "D": P["Ds"], "E": P["Es"], "R1": R1}
for n, f in F.items():
    degs = [sum(e) for e in f]
    td = max(degs)
    top = [e for e in f if sum(e) == td]
    print(n, "terms", len(f), "totdeg", td, "degY,c,b", [max(e[i] for e in f) for i in range(3)],
          "top-form monomials", len(top), "min exps in top", [min(e[i] for e in top) for i in range(3)])
    print("   top:", sorted(top)[:12])
