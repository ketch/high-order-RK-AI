"""Compare NonlinearSolve geo LM (qs_ns_driver.jl logs) and MINPACK (qs_search.py --range logs) on the
starts both arms have finished.

Usage: python3 ns_compare.py outdir        (outdir has geo/ and minpack/ subfolders)
Success: max|order res| < 1e-10 (column 2 of both logs). Prints, per arm: starts, successes with a
Wilson 95% interval, CPU seconds (sum of per-start solve times), CPU seconds per success; the overlap
of successful starts; and Fisher's exact test (two-sided) on the 2x2 table.
"""
import glob
import math
import os
import sys

from scipy.stats import fisher_exact


def read(pattern):
    out = {}
    for f in glob.glob(pattern):
        for line in open(f):
            if line.startswith("#") or not line.strip():
                continue
            v = line.split()
            if v[1] == "CHOLFAIL":
                raise ValueError(f"unexpected CHOLFAIL line in {f}")
            k = int(v[0])
            assert k not in out, f"start {k} twice ({f})"
            out[k] = (float(v[1]), float(v[5]))
    return out


def wilson(s, n, z=1.96):
    if n == 0:
        return (float("nan"), float("nan"))
    p = s / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (max(0.0, c - h), min(1.0, c + h))


def main():
    outdir = sys.argv[1]
    geo = read(os.path.join(outdir, "geo", "log_nsgeo_*.txt"))
    mp = read(os.path.join(outdir, "minpack", "log_*.txt"))
    ks = sorted(set(geo) & set(mp))
    print(f"shared starts finished by both arms: {len(ks)} (geo alone {len(geo)}, minpack alone {len(mp)})")
    succ = {}
    for name, d in (("NS geo", geo), ("MINPACK", mp)):
        s = {k for k in ks if d[k][0] < 1e-10}
        succ[name] = s
        cpu = sum(d[k][1] for k in ks)
        lo, hi = wilson(len(s), len(ks))
        per = f"{cpu / len(s):.0f}" if s else "-"
        print(f"{name:8s} successes {len(s):4d} / {len(ks)}  rate {100 * len(s) / max(1, len(ks)):.2f}% "
              f"[{100 * lo:.2f}, {100 * hi:.2f}]  CPU s {cpu:.0f}  CPU s/success {per}  "
              f"s/start {cpu / max(1, len(ks)):.1f}")
    a, b = succ["NS geo"], succ["MINPACK"]
    print(f"both {len(a & b)}, NS only {len(a - b)}, MINPACK only {len(b - a)}; "
          f"successful starts NS {sorted(a)}, MINPACK {sorted(b)}")
    n = len(ks)
    if n:
        _, pv = fisher_exact([[len(a), n - len(a)], [len(b), n - len(b)]])
        print(f"Fisher exact (two-sided) p = {pv:.3g}")


if __name__ == "__main__":
    main()
