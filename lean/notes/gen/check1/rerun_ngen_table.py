"""Rerun lean/notes/gen/gen_ngen_table.py with its output redirected to a scratch path, then compare
with lean/RKGen/NgenTable.lean. Also checks that the generator imports figures/stage_bounds.py
(no copy of construction) and that construction(p) matches an independent reimplementation of
PROOF.md step 7 (written here from the text of step 7, not from Spec.lean).
Usage: python3 lean/notes/gen/check1/rerun_ngen_table.py SCRATCH_FILE
"""
import sys
from pathlib import Path

root = Path(__file__).resolve().parents[4]
gen = root / "lean" / "notes" / "gen" / "gen_ngen_table.py"
src = gen.read_text()
assert "import stage_bounds" in src and "def construction" not in src, "generator does not import the figure code"
target = 'out = root / "lean" / "RKGen" / "NgenTable.lean"'
assert src.count(target) == 1
scratch = Path(sys.argv[1]).resolve()
src2 = src.replace(target, f"out = Path({str(scratch)!r})").replace(
    "print(f\"wrote {out.relative_to(root)}", "print(f\"wrote {out}")
ns = {"__file__": str(gen), "__name__": "__main__"}
exec(compile(src2, str(gen), "exec"), ns)
new = scratch.read_text()
old = (root / "lean" / "RKGen" / "NgenTable.lean").read_text()
print("identical to NgenTable.lean:", new == old)

# independent step 7
def T(m): return m * (m + 1) // 2
def r(i):
    m = 0
    while T(m) < i: m += 1
    return m
def F(m): return sum(r(i) for i in range(1, m + 1))
def U(m): return T(r(m) - 1) if m >= 1 else 0
def tau(q, k):
    tris = {T(m) for m in range(0, k + 2)}
    return sum(1 for f in range(q + 1, k) if f in tris)
def N(p):
    n = (p - 1) // 2; e = p - n - 2
    nj = lambda j: (n + 1) // 2 ** j - 1
    J = 0
    while nj(J) > 2: J += 1
    s = nj(J)
    for j in range(J):
        a, b = nj(j), nj(j + 1)
        s += b + 1 + F(a - 1) - F(b) + U(a - 1) + tau(b, a - 1)
    s += n + 1
    if e: s += F(e) + U(e) + e
    return s
sb = ns["stage_bounds"]
bad = [p for p in range(3, 401) if N(p) != sb.construction(p)]
print("independent step-7 formula vs construction(p), p=3..400, mismatches:", bad)
print([N(p) for p in (12, 20, 30, 40, 60, 100)])
