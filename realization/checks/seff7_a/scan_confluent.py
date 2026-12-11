"""List c_2 and the node gaps of all stored (7,7) Newton-chart solutions (seff7/data/newton_s7p7_confluent.sol)."""
import sys
fn = sys.argv[1]
hdr = None; k = 0
for ln in open(fn):
    if ln.startswith("# Newton chart seed"):
        hdr = ln.split(); continue
    if ln.startswith("#"): continue
    z = [float(x) for x in ln.split()]
    k += 1
    c = [0.0] + z[:6]
    pairs = sorted((abs(c[i] - c[j]), i + 1, j + 1) for i in range(7) for j in range(i))
    others = min(g for g, i, j in pairs if not (i == 2 and j == 1))
    print(f"{k:2d} seed {hdr[4]} start {hdr[6]:>4s} res {float(hdr[8]):.1e}  c2 = {c[1]: .2e}  closest pair {pairs[0][1:]} "
          f"gap {pairs[0][0]:.1e}; smallest other gap {others:.2e}  max|z| {max(abs(x) for x in z):.1f}")
print("count", k)
