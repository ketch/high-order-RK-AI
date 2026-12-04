"""Constructor: R4 (4th opening relation) persistence when removing combinations of equation groups."""
import sys
import mpmath as mp
mp.mp.dps = 50
sys.argv = sys.argv[:2]
src = open("r4groups.py").read().split("print(\"all:\"")[0]
exec(src)
combos = [
    ["K2", "Wsum", "W.z", "x3.z", "ZX"],
    ["K2", "Wsum", "W.z", "x3.z", "ZX", "D1"],
    ["K2", "Wsum", "W.z", "x3.z", "ZX", "D0"],
    ["K2", "Wsum", "W.z", "x3.z", "ZX", "D1", "D0"],
    ["K2", "Wsum", "W.z", "x3.z", "ZX", "COL"],
]
for cmb in combos:
    print("without", cmb, analyze(lambda n, cmb=cmb: not any(n.startswith(g) for g in cmb)), flush=True)
