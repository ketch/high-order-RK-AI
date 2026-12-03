"""Screen many designs with a few starts each.

Usage: python3 screen.py PREFIX worker nworkers nstarts outdir
Runs every design whose name starts with PREFIX and whose index (sorted) is = worker mod nworkers.
Appends one summary line per design to outdir/summary_{worker}.txt:
    name  best_max_residual  nsolutions  seconds
"""
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import designs  # noqa: E402
import structured2 as S2  # noqa: E402


def main():
    prefix, worker, nworkers, nstarts, outdir = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), \
        int(sys.argv[4]), sys.argv[5]
    os.makedirs(outdir, exist_ok=True)
    names = sorted(n for n in designs.DESIGNS if n.startswith(prefix))
    mine = names[worker::nworkers]
    summ = open(os.path.join(outdir, f"summary_{worker}.txt"), "a")
    for name in mine:
        t0 = time.time()
        d = designs.DESIGNS[name]
        try:
            found = S2.run(d, nstarts, 1, outdir, max_nfev=1500)
        except RuntimeError as e:          # design has no consistent structural point: record it
            print(f"{name} STRUCTURE-INCONSISTENT {e}", file=summ, flush=True)
            continue
        best = np.inf
        for line in open(os.path.join(outdir, f"log2_{name}_seed1.txt")):
            if not line.startswith("#"):
                best = min(best, float(line.split()[2]))
        print(f"{name} {best:.3e} {found} {time.time() - t0:.0f}", file=summ, flush=True)


if __name__ == "__main__":
    main()
