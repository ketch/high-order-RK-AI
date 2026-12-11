# sel.py LOG [n]: rank the GOOD lines of an fpt.jl log (line number in the jsonl = index of the GOOD line); prints the best n
import re, sys
n = int(sys.argv[2]) if len(sys.argv) > 2 else 15
rows = []; k = 0
for l in open(sys.argv[1]):
    if not l.startswith("t ") or " GOOD " not in l: continue
    k += 1
    z = float(re.search(r" z (\S+)", l).group(1)); dm = float(re.search(r"marks (\S+)", l).group(1)); dn = float(re.search(r"nodes (\S+)", l).group(1))
    x = [float(a) for a in re.search(r"x \[([^\]]*)\]", l).group(1).split(",")]; last = [float(a) for a in re.search(r"last \[([^\]]*)\]", l).group(1).split(",")]
    y = [float(a) for a in re.search(r" y \[([^\]]*)\]", l).group(1).split(",")]; rw = float(re.search(r"rows (\S+);", l).group(1))
    dl = min(min(abs(a - b) for b in [0, 1] + x) for a in last) if last else 0
    ymax = max(abs(a - .5) for a in y)
    rows.append((k, z, dm, dn, rw, len(last), dl, ymax, x, last))
good = [r for r in rows if r[5] == 1 and r[7] < .6]
good.sort(key=lambda r: (-min(r[2] / .05, r[3] / .01, r[6] / .05, 1), r[4]))
print(len(rows), "GOOD lines,", len(good), "with one last mark and nodes in [-0.1, 1.1]")
for r in good[:n]: print("line %d z %.0e marks %.3f nodes %.4f rows %.0e last %.4f (dist %.3f) x %s" % (r[0], r[1], r[2], r[3], r[4], r[9][0], r[6], r[8]))
