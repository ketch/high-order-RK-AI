# Convert F4_example of github.com/Shonanu/rk79-structure examples/tableaux.json to the a/b layout of spancheck.
# Usage: python3 -I conv_rk79.py CLONE/examples/tableaux.json COMMIT OUT
import json, re, sys
from fractions import Fraction as F
src, commit, out = sys.argv[1], sys.argv[2], sys.argv[3]
d = json.load(open(src))
t = [t for t in d["tableaux"] if t["name"] == "F4_example"]
assert len(t) == 1
t = t[0]
pat = re.compile(r"^-?\d+(/\d+)?$")
def q(x):
    assert isinstance(x, str) and pat.match(x), x   # exact rationals written as strings only
    return F(x)
A = [[q(x) for x in row] for row in t["A"]]; b = [q(x) for x in t["b"]]; c = [q(x) for x in t["c"]]
s = len(b)
assert s == 9 and len(A) == s and all(len(r) == s for r in A)
assert all(A[i][j] == 0 for i in range(s) for j in range(s) if j >= i), "not strictly lower"
assert [sum(r) for r in A] == c, "c != A1"
lines = [
    "# Explicit 9-stage Runge-Kutta method of order 7, exact rationals: tableau F4 (\"F4_example\").",
    f"# Source: https://github.com/Shonanu/rk79-structure, commit {commit}, file examples/tableaux.json, entry F4_example.",
    "# Author: Mo Qing (as signed in that repository); Zenodo DOI 10.5281/zenodo.25160936.",
    "# License: Apache License 2.0 (text in data/rk79_F4_LICENSE.txt).",
    "# Converted to this layout from examples/tableaux.json; values unchanged (lean/notes/short/attain/conv_rk79.py).",
    "# The source's c equals the row sums of A (checked by the converter); c is not stored here.",
]
for i in range(s):
    for j in range(i):
        if A[i][j] != 0:
            lines.append(f"a {i+1} {j+1} {A[i][j]}")
for i in range(s):
    lines.append(f"b {i+1} {b[i]}")
open(out, "x").write("\n".join(lines) + "\n")
print("written", out, "with", sum(1 for l in lines if l[0] in "ab"), "nonzero entries")
