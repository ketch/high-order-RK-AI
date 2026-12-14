"""Claim 1: re-add the round-ten divisor inequality, sum b and sum p (deg tau <= sum p - 3 sum b).

Newton part recomputed from the raw branch lines of cgpt/order14-24/bb/round10/checks.log
(b = 'value', p = 3*value - cert, times the number of geometric branches); the other rows are read
from the printed table of the same log (their local values were checked twice, FINDINGS 240) [Q].
Data only; no ChatGPT code is run.
"""
from pathlib import Path

ROOT = Path(__file__).resolve().parents[4]
lines = (ROOT / "cgpt/order14-24/bb/round10/checks.log").read_text().splitlines()

nb = npl = 0
nlines = 0
for line in lines:
    w = line.split()
    if " vals " in line and " value " in line and " cert " in line and len(w) > 3 and w[1].isdigit():
        m = int(w[2])
        a = int(w[w.index("value") + 1])
        c = int(w[w.index("cert") + 1])
        nb += m * a
        npl += m * (3 * a - c)
        nlines += 1
print("Newton branch lines:", nlines, " sum b =", nb, " sum p =", npl)

# printed table: rows after 'Newton totals'
start = [i for i, l in enumerate(lines) if l.startswith("Newton totals")][-1]
printed = lines[start].split()
print("printed Newton totals (b, p):", printed[-2], printed[-1])
assert (nb, npl) == (int(printed[-2]), int(printed[-1]))
B, Pp = nb, npl
cols = [int(x) for x in printed[2:10]]
for l in lines[start + 1:]:
    if l.startswith("sum "):
        break
    w = l.split()
    vals = [int(x) for x in w[-10:]]
    cols = [x + y for x, y in zip(cols, vals[:8])]
    B += vals[8]; Pp += vals[9]
print("column sums of X E3 n6 D u T c delta:", cols)
print("sum b =", B, " sum p =", Pp, " bound sum p - 3 sum b =", Pp - 3 * B)
assert cols == [0] * 8 and (B, Pp) == (-4883, 108) and Pp - 3 * B == 14757
print("ALL OK")
