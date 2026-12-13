"""Count the monomials outside <LM(G)> for a file of comma-terminated polynomials written by Singular
(own parser; leading monomials under degrevlex with the variables in the order given, as Singular's dp).
This bounds dim F_p[x]/I from above for any ideal I containing G (G in I is checked by certcheck.c).
Usage: python3 stdmon.py GFILE VARS     (VARS = Ycb or zcb)"""
import sys, itertools
from polys import parse

vars = tuple(sys.argv[2])
txt = "".join(open(sys.argv[1]).read().split())
polys = [parse(p, vars) for p in txt.split(",") if p]
polys = [p for p in polys if p]
def key(e):   # degrevlex, x1 > x2 > x3
    return (sum(e), -e[2], -e[1], -e[0])
lms = [max(p, key=key) for p in polys]
# minimal generators of <LM>
mins = sorted(set(e for e in lms if not any(f != e and all(a <= b for a, b in zip(f, e)) for f in lms)))
pure = [min((e[i] for e in lms if all(e[j] == 0 for j in range(3) if j != i)), default=None) for i in range(3)]
print("%s: %d polynomials, %d distinct leading monomials, %d minimal; pure powers %s" % (
    sys.argv[1].split("/")[-1], len(polys), len(set(lms)), len(mins), dict(zip(vars, pure))))
assert None not in pure, "no pure power for some variable: quotient infinite or not certified"
cnt = sum(1 for m in itertools.product(*(range(k) for k in pure))
          if not any(all(a <= b for a, b in zip(e, m)) for e in mins))
print("monomials outside <LM(G)>: %d" % cnt)
